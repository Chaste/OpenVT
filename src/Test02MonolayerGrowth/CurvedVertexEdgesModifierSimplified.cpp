/*

Copyright (c) 2005-2021, University of Oxford.
All rights reserved.

University of Oxford means the Chancellor, Masters and Scholars of the
University of Oxford, having an administrative office at Wellington
Square, Oxford OX1 2JD, UK.

This file is part of Chaste.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:
 * Redistributions of source code must retain the above copyright notice,
   this list of conditions and the following disclaimer.
 * Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.
 * Neither the name of the University of Oxford nor the names of its
   contributors may be used to endorse or promote products derived from this
   software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE
GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

*/

#include "CurvedVertexEdgesModifierSimplified.hpp"
#include "VertexBasedCellPopulation.hpp"
#include "UblasCustomFunctions.hpp"

#include "VertexMeshWriter.hpp"
#include "MutableMesh.hpp"
#include "VtkMeshWriter.hpp"
#include "Debug.hpp"

#include <algorithm>
#include <chrono>
#include <climits>
#include <iomanip>
#include <iostream>
#include <cmath>
#include <iterator>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>

/*
 * Notes on this version
 * ---------------------
 * Same behaviour as before, made faster by:
 *  - reading node/element index sets by const reference instead of copying them;
 *  - counting shared elements without building a new std::set;
 *  - computing GetNeighbouringNodeIndices() only when (and once) it is actually needed;
 *  - limiting the node-pair search in CheckForNodeEdgeInt() to boundary nodes;
 *  - doing cheap tests before expensive ones and not computing the same distance twice.
 * Code that never ran (commented out, or inside if(false)) has been removed.
 * Where the original contains something that looks unintended, it is kept as it was
 * and marked "NB (kept as original)".
 */

namespace
{

/** Wall-clock seconds since start. */
double SecondsSince(const std::chrono::steady_clock::time_point& rStart)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - rStart).count();
}

/**
 * Number of indices that are in both sets.
 * Same result as std::set_intersection(...).size(), without building a new std::set.
 */
unsigned NumCommonIndices(const std::set<unsigned>& rA, const std::set<unsigned>& rB)
{
    unsigned num_common = 0;
    std::set<unsigned>::const_iterator it_a = rA.begin();
    std::set<unsigned>::const_iterator it_b = rB.begin();
    while (it_a != rA.end() && it_b != rB.end())
    {
        if (*it_a < *it_b)
        {
            ++it_a;
        }
        else if (*it_b < *it_a)
        {
            ++it_b;
        }
        else
        {
            ++num_common;
            ++it_a;
            ++it_b;
        }
    }
    return num_common;
}

/**
 * Indices that are in both sets, in ascending order
 * (the same contents and order as std::set_intersection into a std::set).
 */
std::vector<unsigned> CommonIndices(const std::set<unsigned>& rA, const std::set<unsigned>& rB)
{
    std::vector<unsigned> common;
    std::set_intersection(rA.begin(), rA.end(), rB.begin(), rB.end(), std::back_inserter(common));
    return common;
}

/**
 * Computes a node's neighbouring node indices the first time they are asked for and reuses them after.
 * Only valid while the mesh is not modified.
 */
template<unsigned DIM>
class LazyNeighbourSets
{
public:
    explicit LazyNeighbourSets(VertexBasedCellPopulation<DIM>* pCellPopulation)
        : mpCellPopulation(pCellPopulation)
    {
        mCache.reserve(4);
    }

    /** @return whether node b is a neighbour of node a (same as IsNodeABNeighbours(a, b)). */
    bool IsNeighbour(unsigned a, unsigned b)
    {
        const std::set<unsigned>& r_neighbours = rGetNeighbours(a);
        return r_neighbours.find(b) != r_neighbours.end();
    }

private:
    const std::set<unsigned>& rGetNeighbours(unsigned nodeIndex)
    {
        for (unsigned i = 0; i < mCache.size(); ++i)
        {
            if (mCache[i].first == nodeIndex)
            {
                return mCache[i].second;
            }
        }
        mCache.push_back(std::make_pair(nodeIndex, mpCellPopulation->GetNeighbouringNodeIndices(nodeIndex)));
        return mCache.back().second;
    }

    VertexBasedCellPopulation<DIM>* mpCellPopulation;
    std::vector<std::pair<unsigned, std::set<unsigned> > > mCache;
};

/**
 * Used by Remove4NodeVoid(). Returns true if, in any element containing pCentre, the node just
 * before pCentre (unless it is one of the excluded nodes) is a boundary node contained in exactly
 * one element.
 */
template<unsigned DIM>
bool HasFreeBoundaryNodeBefore(MutableVertexMesh<DIM,DIM>* pMesh, Node<DIM>* pCentre,
                               unsigned exclude1, unsigned exclude2, unsigned exclude3)
{
    const unsigned centre_index = pCentre->GetIndex();
    const std::set<unsigned>& r_elements = pCentre->rGetContainingElementIndices();
    for (std::set<unsigned>::const_iterator elem_it = r_elements.begin(); elem_it != r_elements.end(); ++elem_it)
    {
        VertexElement<DIM,DIM>* p_element = pMesh->GetElement(*elem_it);
        const unsigned num_nodes = p_element->GetNumNodes();
        for (unsigned local_index = 0; local_index < num_nodes; ++local_index)
        {
            const unsigned global_index = p_element->GetNodeGlobalIndex(local_index);
            if (global_index == exclude1 || global_index == exclude2 || global_index == exclude3)
            {
                continue;
            }
            if (p_element->GetNodeGlobalIndex((local_index + 1) % num_nodes) != centre_index)
            {
                continue;
            }
            Node<DIM>* p_node = pMesh->GetNode(global_index);
            if (p_node->rGetContainingElementIndices().size() == 1 && p_node->IsBoundaryNode())
            {
                return true;
            }
        }
    }
    return false;
}

/**
 * Uniform grid over a list of nodes, for finding the nodes near a point without checking every node.
 * GetCandidates() returns every node in the point's cell and the neighbouring cells (3x3 in 2D), so
 * with a cell width larger than the search radius it never misses a node within that radius.
 * Only valid for non-periodic distances (b - a), and while the nodes don't move.
 */
template<unsigned DIM>
class NodeGrid
{
public:
    /**
     * Put every node into its cell.
     * @return false if the grid can't be used (zero cell width, or too many cells along one axis)
     */
    bool Build(const std::vector<Node<DIM>*>& rNodes, double cellWidth)
    {
        mCells.clear();
        if (rNodes.empty() || !(cellWidth > 0.0))
        {
            return false;
        }
        mCellWidth = cellWidth;

        mMin = rNodes[0]->rGetLocation();
        for (unsigned i = 1; i < rNodes.size(); ++i)
        {
            const c_vector<double, DIM>& r_location = rNodes[i]->rGetLocation();
            for (unsigned d = 0; d < DIM; ++d)
            {
                mMin[d] = std::min(mMin[d], r_location[d]);
            }
        }

        mCells.reserve(rNodes.size());
        for (unsigned i = 0; i < rNodes.size(); ++i)
        {
            long long coords[3] = {0, 0, 0};
            if (!GetCellCoords(rNodes[i]->rGetLocation(), coords))
            {
                mCells.clear();
                return false;
            }
            mCells[Key(coords)].push_back(i);   // i increases, so each cell's list stays sorted
        }
        return true;
    }

    /**
     * Positions (in the list given to Build()) of all nodes in the cells around rLocation, ascending.
     */
    void GetCandidates(const c_vector<double, DIM>& rLocation, std::vector<unsigned>& rCandidates) const
    {
        rCandidates.clear();
        long long centre[3] = {0, 0, 0};
        if (!GetCellCoords(rLocation, centre))
        {
            return;
        }

        unsigned num_neighbouring_cells = 1;
        for (unsigned d = 0; d < DIM; ++d)
        {
            num_neighbouring_cells *= 3;
        }

        for (unsigned combination = 0; combination < num_neighbouring_cells; ++combination)
        {
            long long coords[3] = {0, 0, 0};
            unsigned remainder = combination;
            bool inside = true;
            for (unsigned d = 0; d < DIM; ++d)
            {
                coords[d] = centre[d] + static_cast<long long>(remainder % 3) - 1;
                remainder /= 3;
                if (coords[d] < 0 || coords[d] >= MAX_CELLS_PER_AXIS)
                {
                    inside = false;
                }
            }
            if (!inside)
            {
                continue;
            }

            typename std::unordered_map<unsigned long long, std::vector<unsigned> >::const_iterator it = mCells.find(Key(coords));
            if (it != mCells.end())
            {
                rCandidates.insert(rCandidates.end(), it->second.begin(), it->second.end());
            }
        }
        std::sort(rCandidates.begin(), rCandidates.end());
    }

private:
    static const long long MAX_CELLS_PER_AXIS = (1LL << 21);

    bool GetCellCoords(const c_vector<double, DIM>& rLocation, long long coords[3]) const
    {
        for (unsigned d = 0; d < DIM && d < 3; ++d)
        {
            const double cell = std::floor((rLocation[d] - mMin[d]) / mCellWidth);
            if (!(cell >= 0.0 && cell < static_cast<double>(MAX_CELLS_PER_AXIS)))
            {
                return false;
            }
            coords[d] = static_cast<long long>(cell);
        }
        return true;
    }

    static unsigned long long Key(const long long coords[3])
    {
        return static_cast<unsigned long long>(coords[0])
             | (static_cast<unsigned long long>(coords[1]) << 21)
             | (static_cast<unsigned long long>(coords[2]) << 42);
    }

    double mCellWidth = 1.0;
    c_vector<double, DIM> mMin;
    std::unordered_map<unsigned long long, std::vector<unsigned> > mCells;
};

/**
 * Whether GetVectorFromAtoB(a, b) is the plain difference b - a across the extent of these nodes.
 * It isn't on periodic meshes (e.g. cylindrical), where the vector wraps around; the grid then can't be used.
 */
template<unsigned DIM>
bool HasPlainDistances(MutableVertexMesh<DIM,DIM>* pMesh, const std::vector<Node<DIM>*>& rNodes)
{
    if (rNodes.empty())
    {
        return true;
    }
    c_vector<double, DIM> lo = rNodes[0]->rGetLocation();
    c_vector<double, DIM> hi = lo;
    for (unsigned i = 1; i < rNodes.size(); ++i)
    {
        const c_vector<double, DIM>& r_location = rNodes[i]->rGetLocation();
        for (unsigned d = 0; d < DIM; ++d)
        {
            lo[d] = std::min(lo[d], r_location[d]);
            hi[d] = std::max(hi[d], r_location[d]);
        }
    }
    const c_vector<double, DIM> lo_to_hi = pMesh->GetVectorFromAtoB(lo, hi);
    for (unsigned d = 0; d < DIM; ++d)
    {
        const double extent = hi[d] - lo[d];
        if (std::fabs(lo_to_hi[d] - extent) > 1e-8 * (1.0 + extent))
        {
            return false;
        }
    }
    return true;
}

} // namespace

template<unsigned DIM>
CurvedVertexEdgesModifierSimplified<DIM>::CurvedVertexEdgesModifierSimplified()
    : AbstractCellBasedSimulationModifier<DIM>(),
    mMaxEdgeLength(0.7), //0.10
    mMinEdgeLength(0.3), //0.025
    mReMeshSeconds(0.0),
    mNumReMeshes(0),
    mModifierSeconds(0.0),
    mSetupSolveSeconds(0.0),
    mOutsideSeconds(0.0),
    mNumTimeSteps(0),
    mHasLastModifierEnd(false),
    mUseSpatialGrid(true),
    mPrintTimingReport(false)
{
    const char* names[NUM_TIMED_STEPS] = {"RefineEdges", "SmoothEdges", "CheckFor3NodeVoids", "PerformBoundaryT3",
                                          "CheckForNodeEdgeInt", "ClearFreeInternalNodes", "CheckForInternalNode",
                                          "CleanUpRogueNodes"};
    for (unsigned i = 0; i < NUM_TIMED_STEPS; ++i)
    {
        StepTiming timing;
        timing.name = names[i];
        timing.seconds = 0.0;
        timing.calls = 0;
        timing.changes = 0;
        timing.sweeps = 0;
        mStepTimings.push_back(timing);
    }
}

template<unsigned DIM>
CurvedVertexEdgesModifierSimplified<DIM>::~CurvedVertexEdgesModifierSimplified()
{
    if (mPrintTimingReport && mNumTimeSteps > 0)
    {
        PrintTimingReport(std::cout);
    }
}

template<unsigned DIM>
void CurvedVertexEdgesModifierSimplified<DIM>::TimedReMeshBoundary(MutableVertexMesh<DIM,DIM>* pMesh)
{
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    pMesh->ReMeshBoundary();
    mReMeshSeconds += SecondsSince(start);
    mNumReMeshes++;
}

template<unsigned DIM>
void CurvedVertexEdgesModifierSimplified<DIM>::PrintTimingReport(std::ostream& rOut) const
{
    const std::ios::fmtflags old_flags = rOut.flags();
    const std::streamsize old_precision = rOut.precision();

    const double measured_total = mModifierSeconds + mOutsideSeconds;
    auto percent = [](double part, double whole) { return (whole > 0.0) ? 100.0 * part / whole : 0.0; };

    double steps_seconds = 0.0;
    unsigned long long total_changes = 0;
    for (unsigned i = 0; i < mStepTimings.size(); ++i)
    {
        steps_seconds += mStepTimings[i].seconds;
        total_changes += mStepTimings[i].changes;
    }
    const double other_seconds = mModifierSeconds - steps_seconds - mReMeshSeconds;

    rOut << "\n===== CurvedVertexEdgesModifierSimplified timing =====\n";
    rOut << std::fixed << std::setprecision(3);
    rOut << "Time steps: " << mNumTimeSteps << "\n";
    rOut << "Wall time from the end of SetupSolve to the end of the last time step: " << measured_total << " s\n";
    rOut << "  this modifier:          " << std::setw(12) << mModifierSeconds << " s  (" << std::setw(5) << std::setprecision(1) << percent(mModifierSeconds, measured_total) << " %)\n" << std::setprecision(3);
    rOut << "  rest of the simulation: " << std::setw(12) << mOutsideSeconds << " s  (" << std::setw(5) << std::setprecision(1) << percent(mOutsideSeconds, measured_total) << " %)\n" << std::setprecision(3);
    rOut << "SetupSolve (initial edge refinement, not included above): " << mSetupSolveSeconds << " s\n\n";

    rOut << "Inside the modifier:\n";
    rOut << std::left << std::setw(26) << "  step" << std::right
         << std::setw(12) << "time (s)" << std::setw(10) << "% mod."
         << std::setw(12) << "calls" << std::setw(12) << "changes" << std::setw(10) << "sweeps" << "\n";
    for (unsigned i = 0; i < mStepTimings.size(); ++i)
    {
        const StepTiming& r_timing = mStepTimings[i];
        rOut << std::left << std::setw(26) << ("  " + r_timing.name) << std::right
             << std::setw(12) << std::setprecision(3) << r_timing.seconds
             << std::setw(10) << std::setprecision(1) << percent(r_timing.seconds, mModifierSeconds)
             << std::setw(12) << r_timing.calls << std::setw(12) << r_timing.changes;
        if (r_timing.sweeps > 0)
        {
            rOut << std::setw(10) << r_timing.sweeps;
        }
        rOut << "\n";
    }
    rOut << std::left << std::setw(26) << "  ReMeshBoundary (all)" << std::right
         << std::setw(12) << std::setprecision(3) << mReMeshSeconds
         << std::setw(10) << std::setprecision(1) << percent(mReMeshSeconds, mModifierSeconds)
         << std::setw(12) << mNumReMeshes << "\n";
    rOut << std::left << std::setw(26) << "  other (loop overhead)" << std::right
         << std::setw(12) << std::setprecision(3) << other_seconds
         << std::setw(10) << std::setprecision(1) << percent(other_seconds, mModifierSeconds) << "\n\n";

    const double n = static_cast<double>(mNumTimeSteps);
    rOut << std::setprecision(3)
         << "Per time step: " << 1000.0 * mModifierSeconds / n << " ms in this modifier, "
         << 1000.0 * mOutsideSeconds / n << " ms in the rest of the simulation, "
         << static_cast<double>(mNumReMeshes) / n << " ReMeshBoundary calls, "
         << static_cast<double>(total_changes) / n << " changes\n";
    rOut << "=======================================================\n" << std::flush;

    rOut.flags(old_flags);
    rOut.precision(old_precision);
}

template<unsigned DIM>
void CurvedVertexEdgesModifierSimplified<DIM>::UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    typedef std::chrono::steady_clock Clock;
    const Clock::time_point modifier_start = Clock::now();

    // Time since this modifier last finished = the rest of the previous time step
    if (mHasLastModifierEnd)
    {
        mOutsideSeconds += std::chrono::duration<double>(modifier_start - mLastModifierEnd).count();
    }
    mNumTimeSteps++;

    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));

    const unsigned max_iterations = 100;  // edge refinement: maximum calls per pass (as before)
    const unsigned max_sweeps = 100;      // other steps: maximum full sweeps of the node list per pass
    const unsigned max_changes_at_one_node = 10;  // safety: then move on, so one node can't stall a sweep

    // Add one call's time to a step's totals, leaving out any ReMeshBoundary() calls made inside it
    // (those are counted under ReMeshBoundary)
    auto record_call = [&](unsigned stepId, const Clock::time_point& rCallStart, double reMeshSecondsBefore, bool changed)
    {
        StepTiming& r_timing = mStepTimings[stepId];
        r_timing.seconds += SecondsSince(rCallStart) - (mReMeshSeconds - reMeshSecondsBefore);
        r_timing.calls++;
        if (changed)
        {
            r_timing.changes++;
        }
    };

    typedef bool (CurvedVertexEdgesModifierSimplified<DIM>::*ResumableStep)(AbstractCellPopulation<DIM,DIM>&, unsigned, unsigned&);

    /*
     * Run one clean-up step over the whole node list without restarting from node 0 after every change:
     *  - the step scans from start_index and stops at its first change (returning the node index);
     *  - remesh the boundary, then resume the scan from that same node (it may need fixing again);
     *  - when the scan reaches the end of the list, start a new sweep from node 0;
     *  - stop after a sweep that makes no change.
     * The final clean sweep also catches anything the resumed scans skipped, e.g. a node before
     * the cursor that a later change affected, or nodes whose indices shifted during remeshing.
     */
    auto run_until_no_change = [&](unsigned stepId, ResumableStep step, unsigned pass)
    {
        for (unsigned sweep = 0; sweep < max_sweeps; ++sweep)
        {
            mStepTimings[stepId].sweeps++;

            bool changed_this_sweep = false;
            unsigned node_index = 0;
            unsigned last_changed_node = UINT_MAX;
            unsigned num_changes_at_node = 0;

            while (true)
            {
                const Clock::time_point call_start = Clock::now();
                const double remesh_before = mReMeshSeconds;
                const bool changed = (this->*step)(rCellPopulation, pass, node_index);
                record_call(stepId, call_start, remesh_before, changed);
                if (!changed)
                {
                    break;
                }

                changed_this_sweep = true;
                TimedReMeshBoundary(p_mesh);

                if (node_index == last_changed_node)
                {
                    num_changes_at_node++;
                }
                else
                {
                    last_changed_node = node_index;
                    num_changes_at_node = 1;
                }
                if (num_changes_at_node >= max_changes_at_one_node)
                {
                    node_index++;
                }
            }

            if (!changed_this_sweep)
            {
                break;
            }
        }
    };

    // The original outer while loop always ran exactly two passes:
    //  - pass 0 refines edges but does not smooth (recheck_mesh started false);
    //  - pass 1 smooths but does not refine edges (refinement only ran when how_many_times_here == 0).
    for (unsigned pass = 0; pass < 2; ++pass)
    {
        if (pass == 0)
        {
            // Refinement remeshes after every call, including the last one.
            for (unsigned iter = 0; iter <= max_iterations; ++iter)
            {
                const Clock::time_point call_start = Clock::now();
                const double remesh_before = mReMeshSeconds;
                const bool changed = RefineEdges(rCellPopulation, pass);
                record_call(REFINE_EDGES, call_start, remesh_before, changed);

                TimedReMeshBoundary(p_mesh);
                if (!changed)
                {
                    break;
                }
            }
        }
        else
        {
            run_until_no_change(SMOOTH_EDGES, &CurvedVertexEdgesModifierSimplified<DIM>::SmoothEdges, pass);
        }

        run_until_no_change(CHECK_3_NODE_VOIDS, &CurvedVertexEdgesModifierSimplified<DIM>::CheckFor3NodeVoids, pass);
        run_until_no_change(PERFORM_BOUNDARY_T3, &CurvedVertexEdgesModifierSimplified<DIM>::PerformBoundaryT3, pass);
        run_until_no_change(CHECK_NODE_EDGE_INT, &CurvedVertexEdgesModifierSimplified<DIM>::CheckForNodeEdgeInt, pass);
        run_until_no_change(CLEAR_FREE_INTERNAL_NODES, &CurvedVertexEdgesModifierSimplified<DIM>::ClearFreeInternalNodes, pass);
        run_until_no_change(CHECK_INTERNAL_NODE, &CurvedVertexEdgesModifierSimplified<DIM>::CheckForInternalNode, pass);

        // Relabels every node in a single pass and never reports a change, so one call is all it ever did
        {
            const Clock::time_point call_start = Clock::now();
            const double remesh_before = mReMeshSeconds;
            CleanUpRogueNodes(rCellPopulation, pass);
            record_call(CLEAN_UP_ROGUE_NODES, call_start, remesh_before, false);
        }
    }

    mModifierSeconds += SecondsSince(modifier_start);
    mLastModifierEnd = Clock::now();
    mHasLastModifierEnd = true;
}

template<unsigned DIM>
void CurvedVertexEdgesModifierSimplified<DIM>::SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory)
{
    const std::chrono::steady_clock::time_point setup_start = std::chrono::steady_clock::now();

    // Refine at the start too: at most 11 calls, so we don't get stuck here forever (happens in a growing monolayer).
    for (unsigned how_many_times_here = 0; how_many_times_here <= 10; ++how_many_times_here)
    {
        if (!RefineEdges(rCellPopulation, how_many_times_here))
        {
            break;
        }
    }

    mSetupSolveSeconds += SecondsSince(setup_start);
    mLastModifierEnd = std::chrono::steady_clock::now();
    mHasLastModifierEnd = true;
}

/*
 * Two-argument versions: one scan from node 0 (same behaviour as before).
 */
template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::SmoothEdges(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here)
{
    unsigned start_index = 0;
    return SmoothEdges(rCellPopulation, numb_times_here, start_index);
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::CheckFor3NodeVoids(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here)
{
    unsigned start_index = 0;
    return CheckFor3NodeVoids(rCellPopulation, numb_times_here, start_index);
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::PerformBoundaryT3(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here)
{
    unsigned start_index = 0;
    return PerformBoundaryT3(rCellPopulation, numb_times_here, start_index);
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::CheckForNodeEdgeInt(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here)
{
    unsigned start_index = 0;
    return CheckForNodeEdgeInt(rCellPopulation, numb_times_here, start_index);
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::ClearFreeInternalNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here)
{
    unsigned start_index = 0;
    return ClearFreeInternalNodes(rCellPopulation, numb_times_here, start_index);
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::CheckForInternalNode(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here)
{
    unsigned start_index = 0;
    return CheckForInternalNode(rCellPopulation, numb_times_here, start_index);
}

template<unsigned DIM>
double CurvedVertexEdgesModifierSimplified<DIM>::DistanceToEdgeFromPoint(const c_vector<double, DIM>& rP1, const c_vector<double, DIM>& rP2, const c_vector<double, DIM>& rP0)
{
    // Line is P1-------P2
    // Point is    P0
    if (DIM == 2)
    {
        double numerator = fabs((rP2[0] - rP1[0])*(rP1[1] - rP0[1]) - (rP1[0] - rP0[0])*(rP2[1] - rP1[1]));
        double denominator = sqrt((rP2[0] - rP1[0])*(rP2[0] - rP1[0]) + (rP2[1] - rP1[1])*(rP2[1] - rP1[1]));

        return numerator/denominator;
    }
    else
    {
        return 0.0;
    }
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::IsNodeABNeighbours(unsigned node_a, unsigned node_b, AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    const std::set<unsigned> node_neighbours = p_cell_population->GetNeighbouringNodeIndices(node_a);
    return node_neighbours.find(node_b) != node_neighbours.end();
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::Remove3NodeVoid(bool performed_edge_mod, unsigned node_index, Node<DIM>* p_neighbour_node_1, Node<DIM>* p_neighbour_node_2, VertexBasedCellPopulation<DIM>* p_cell_population, MutableVertexMesh<DIM,DIM>* p_mesh)
{
    bool performed_edge_modifier = performed_edge_mod;

    const double void_area_threshold = 0.1;

    Node<DIM>* p_node = p_mesh->GetNode(node_index);
    Node<DIM>* p_boundary_1 = p_neighbour_node_1;
    Node<DIM>* p_boundary_2 = p_neighbour_node_2;

    const c_vector<double, DIM>& r_node = p_node->rGetLocation();
    const c_vector<double, DIM>& r_boundary_1 = p_boundary_1->rGetLocation();
    const c_vector<double, DIM>& r_boundary_2 = p_boundary_2->rGetLocation();

    // Each of these is reused for the void area and for the new node position
    const c_vector<double, DIM> node_to_boundary_1 = p_mesh->GetVectorFromAtoB(r_node, r_boundary_1);
    const c_vector<double, DIM> node_to_boundary_2 = p_mesh->GetVectorFromAtoB(r_node, r_boundary_2);

    // Heron's formula
    const double a = norm_2(node_to_boundary_1);
    const double b = norm_2(node_to_boundary_2);
    const double c = norm_2(p_mesh->GetVectorFromAtoB(r_boundary_1, r_boundary_2));
    const double s = 0.5*(a+b+c);

    const double void_area = sqrt(s*(s-a)*(s-b)*(s-c));

    if (void_area < void_area_threshold)
    {
        // Centroid of the three nodes (computed before any node moves)
        const c_vector<double, DIM> nodes_midpoint = p_node->rGetLocation()
            + node_to_boundary_1 / 3.0
            + node_to_boundary_2 / 3.0;

        /*          \             /
        *            \   (Cell)  /
        *             o---------o
        *              \       /
        *               \ (v) /
        *                \   /
        *     (Cell)       o     (Cell)
        *                /   \
        *               /     \
        *         -----o  (v)  o-----
        */
        p_mesh->PerformNodeMerge(p_node, p_boundary_1);
        p_node->SetAsBoundaryNode(true);
        Node<DIM>* p_merged_node = p_boundary_1;

        if (p_boundary_1->IsDeleted())
        {
            p_merged_node = p_node;
        }
        p_mesh->PerformNodeMerge(p_boundary_2, p_merged_node);
        p_boundary_2->SetAsBoundaryNode(true);
        if (p_merged_node->IsDeleted())
        {
            p_merged_node = p_boundary_2;
        }
        p_merged_node->rGetModifiableLocation() = nodes_midpoint;
        p_merged_node->SetAsBoundaryNode(true);

        performed_edge_modifier = true;
    }

    return performed_edge_modifier;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::Remove4NodeVoid(bool performed_edge_mod, unsigned node_index, unsigned node_neighbour_1, unsigned node_neighbour_2, VertexBasedCellPopulation<DIM>* p_cell_population, MutableVertexMesh<DIM,DIM>* p_mesh)
{
    const double void_area_threshold = 0.05;

    // Nodes that neighbour both node_neighbour_1 and node_neighbour_2 (ascending order)
    const std::vector<unsigned> shared_neighbours = CommonIndices(
        p_cell_population->GetNeighbouringNodeIndices(node_neighbour_1),
        p_cell_population->GetNeighbouringNodeIndices(node_neighbour_2));

    if (shared_neighbours.size() != 2)
    {
        return performed_edge_mod;
    }

    const unsigned shared_neigh_1 = shared_neighbours[0];
    const unsigned shared_neigh_2 = shared_neighbours[1];

    Node<DIM>* p_tmp_1 = p_mesh->GetNode(shared_neigh_1);
    Node<DIM>* p_tmp_2 = p_mesh->GetNode(shared_neigh_2);

    // The fourth corner of the void is whichever shared neighbour is not node_index
    // (the two branches of the original code differed only in this choice)
    Node<DIM>* p_boundary_3 = nullptr;
    if (node_index == shared_neigh_1 && p_tmp_2->IsBoundaryNode())
    {
        p_boundary_3 = p_tmp_2;
    }
    else if (node_index == shared_neigh_2 && p_tmp_1->IsBoundaryNode())
    {
        p_boundary_3 = p_tmp_1;
    }
    else
    {
        return performed_edge_mod;
    }

    Node<DIM>* p_boundary_1 = p_mesh->GetNode(node_neighbour_1);
    Node<DIM>* p_boundary_2 = p_mesh->GetNode(node_neighbour_2);
    Node<DIM>* p_node = p_mesh->GetNode(node_index);

    const c_vector<double, DIM>& r_node = p_node->rGetLocation();
    const c_vector<double, DIM>& r_boundary_1 = p_boundary_1->rGetLocation();
    const c_vector<double, DIM>& r_boundary_2 = p_boundary_2->rGetLocation();
    const c_vector<double, DIM>& r_boundary_3 = p_boundary_3->rGetLocation();

    const c_vector<double, DIM> node_to_boundary_1 = p_mesh->GetVectorFromAtoB(r_node, r_boundary_1);
    const c_vector<double, DIM> node_to_boundary_2 = p_mesh->GetVectorFromAtoB(r_node, r_boundary_2);

    // Void = two triangles that share the edge boundary_1 -- boundary_2 (Heron's formula)
    const double a1 = norm_2(node_to_boundary_1);
    const double b1 = norm_2(node_to_boundary_2);
    const double c1 = norm_2(p_mesh->GetVectorFromAtoB(r_boundary_1, r_boundary_2));
    const double s1 = 0.5*(a1+b1+c1);

    const double void_area_1 = sqrt(s1*(s1-a1)*(s1-b1)*(s1-c1));

    const double a2 = norm_2(p_mesh->GetVectorFromAtoB(r_boundary_3, r_boundary_1));
    const double b2 = norm_2(p_mesh->GetVectorFromAtoB(r_boundary_3, r_boundary_2));
    const double c2 = c1;
    const double s2 = 0.5*(a2+b2+c2);

    const double void_area_2 = sqrt(s2*(s2-a2)*(s2-b2)*(s2-c2));

    if (void_area_1 + void_area_2 < void_area_threshold)
    {
        const c_vector<double, DIM> nodes_midpoint = p_node->rGetLocation()
            + node_to_boundary_1 / 4.0
            + node_to_boundary_2 / 4.0
            + p_mesh->GetVectorFromAtoB(r_node, r_boundary_3) / 4.0;

        // The merged node is a boundary node if A, B or C has a free boundary node just before it
        // (not counting the void's own corners)
        const unsigned node_A_index = p_node->GetIndex();
        const unsigned node_B_index = p_boundary_1->GetIndex();
        const unsigned node_C_index = p_boundary_2->GetIndex();
        const unsigned node_D_index = shared_neigh_2; // NB (kept as original): equals node_A_index when node_index == shared_neigh_2

        const bool is_boundary =
               HasFreeBoundaryNodeBefore(p_mesh, p_node,       node_B_index, node_C_index, node_D_index)
            || HasFreeBoundaryNodeBefore(p_mesh, p_boundary_1, node_A_index, node_C_index, node_D_index)
            || HasFreeBoundaryNodeBefore(p_mesh, p_boundary_2, node_B_index, node_A_index, node_D_index);

        p_mesh->PerformNodeMerge(p_node, p_boundary_1);

        Node<DIM>* p_merged_node = p_boundary_1;

        if (p_boundary_1->IsDeleted())
        {
            p_merged_node = p_node;
        }
        p_mesh->PerformNodeMerge(p_boundary_2, p_merged_node);
        if (p_merged_node->IsDeleted())
        {
            p_merged_node = p_boundary_2;
        }
        p_mesh->PerformNodeMerge(p_boundary_3, p_merged_node);
        if (p_merged_node->IsDeleted())
        {
            p_merged_node = p_boundary_3;
        }

        p_merged_node->rGetModifiableLocation() = nodes_midpoint;
        p_merged_node->SetAsBoundaryNode(is_boundary);

        TimedReMeshBoundary(p_mesh);
        return true;
    }

    return performed_edge_mod;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::RelabelNeighbourAfterInternalNodeDeletion(Node<DIM>* pNeighbourNode, unsigned deletedNodeIndex, VertexBasedCellPopulation<DIM>* p_cell_population, MutableVertexMesh<DIM,DIM>* p_mesh)
{
    // Must be called after the internal node has been removed from its elements
    const std::set<unsigned> node_neighbours = p_cell_population->GetNeighbouringNodeIndices(pNeighbourNode->GetIndex());

    bool is_boundary = false;
    unsigned numb_boundary_neighs = 0;
    for (std::set<unsigned>::const_iterator neighbour_iter = node_neighbours.begin();
         neighbour_iter != node_neighbours.end();
         ++neighbour_iter)
    {
        const unsigned node_neigh_index = *neighbour_iter;
        Node<DIM>* p_node_iter = p_mesh->GetNode(node_neigh_index);
        if (p_node_iter->IsBoundaryNode())
        {
            numb_boundary_neighs++;
            if (node_neigh_index != deletedNodeIndex && p_node_iter->rGetContainingElementIndices().size() == 1)
            {
                is_boundary = true;
            }
        }
    }
    if (!is_boundary && (numb_boundary_neighs == (node_neighbours.size() - 1) || numb_boundary_neighs == 3))
    {
        is_boundary = true;
    }

    pNeighbourNode->SetAsBoundaryNode(is_boundary);
    return is_boundary;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::RefineEdges(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here)
{
    if (dynamic_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation) == nullptr)
    {
        EXCEPTION("VertexBoundaryRefinementModifier is to be used with a VertexBasedCellPopulation only");
    }

    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));

    // Compare squared lengths so we never take a square root
    const double max_edge_length_sq = mMaxEdgeLength * mMaxEdgeLength;
    const double min_edge_length_sq = mMinEdgeLength * mMinEdgeLength;

    bool recheck_edges = false;

    for (typename VertexMesh<DIM,DIM>::VertexElementIterator elem_iter = p_mesh->GetElementIteratorBegin();
         elem_iter != p_mesh->GetElementIteratorEnd();
         ++elem_iter)
    {
        CellPtr p_cell = p_cell_population->GetCellUsingLocationIndex(elem_iter->GetIndex());
        if (!p_cell->GetCellData()->GetItem("IsBoundaryCell"))
        {
            continue;
        }

        // Safe to cache: every change to the mesh below is followed straight away by a break
        const unsigned num_nodes = elem_iter->GetNumNodes();

        for (unsigned node_local_index = 0; node_local_index < num_nodes; node_local_index++)
        {
            // Node pointers straight from the element (same pointers as p_mesh->GetNode(global index))
            Node<DIM>* p_node_a = elem_iter->GetNode(node_local_index);
            Node<DIM>* p_node_b = elem_iter->GetNode((node_local_index + 1) % num_nodes);

            if (!(p_node_a->IsBoundaryNode() && p_node_b->IsBoundaryNode()))
            {
                continue;
            }

            // Cheap length test first: most edges are within [min, max] and need nothing more
            const c_vector<double,DIM> edge = p_mesh->GetVectorFromAtoB(p_node_a->rGetLocation(), p_node_b->rGetLocation());
            const double edge_length_sq = inner_prod(edge, edge);

            const bool too_long  = (edge_length_sq > max_edge_length_sq);
            const bool too_short = !too_long && (edge_length_sq < min_edge_length_sq);
            if (!too_long && !too_short)
            {
                continue;
            }

            const std::set<unsigned>& node_a_elem_indices = p_node_a->rGetContainingElementIndices();
            const std::set<unsigned>& node_b_elem_indices = p_node_b->rGetContainingElementIndices();

            // Boundary edge <=> exactly one element contains both nodes
            if (NumCommonIndices(node_a_elem_indices, node_b_elem_indices) != 1)
            {
                continue;
            }

            if (too_long)
            {
                p_mesh->DivideEdge(p_node_a, p_node_b);
                recheck_edges = true;
                break;
            }

            // Too short: only delete a free boundary node, never a vertex shared between cells
            if (node_a_elem_indices.size() >= 2 && node_b_elem_indices.size() == 1)
            {
                p_mesh->PerformNodeMerge(p_node_a, p_node_b);
                p_node_a->SetAsBoundaryNode(true);
                recheck_edges = true;
                break;
            }
            else if (node_b_elem_indices.size() >= 2 && node_a_elem_indices.size() == 1)
            {
                p_mesh->PerformNodeMerge(p_node_b, p_node_a);
                p_node_b->SetAsBoundaryNode(true);
                recheck_edges = true;
                break;
            }
        }
    }

    return recheck_edges;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::ClearFreeInternalNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here, unsigned& rNodeIndex)
{
    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));

    for (unsigned node_index = rNodeIndex; node_index < p_mesh->GetNumAllNodes(); ++node_index)
    {
        Node<DIM>* p_node = p_mesh->GetNode(node_index);
        if (p_node->IsDeleted())
        {
            continue;
        }

        // Internal node in only one or two elements
        const std::size_t num_containing_elements = p_node->rGetContainingElementIndices().size();
        if (p_node->IsBoundaryNode() || !(num_containing_elements == 1 || num_containing_elements == 2))
        {
            continue;
        }

        const std::set<unsigned> node_neighbours = p_cell_population->GetNeighbouringNodeIndices(node_index);
        const c_vector<double, DIM>& r_node = p_node->rGetLocation();

        // Merge into the nearest neighbour
        double min_dist = 10.0;
        unsigned node_to_merge = UINT_MAX;
        for (std::set<unsigned>::const_iterator neighbour_iter = node_neighbours.begin();
             neighbour_iter != node_neighbours.end();
             ++neighbour_iter)
        {
            const unsigned neighbour_index = *neighbour_iter;
            const double dist = norm_2(p_mesh->GetVectorFromAtoB(r_node, p_mesh->GetNode(neighbour_index)->rGetLocation()));
            if (dist < min_dist)
            {
                min_dist = dist;
                node_to_merge = neighbour_index;
            }
        }
        if (min_dist < 10)
        {
            Node<DIM>* p_merge_node = p_mesh->GetNode(node_to_merge);
            p_mesh->PerformNodeMerge(p_merge_node, p_node);
            rNodeIndex = node_index;
            return true;
        }
    }

    return false;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::DirtyHack(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here)
{
    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));

    const double distanceBetweenVerteciesThreshold = 2.0*p_mesh->GetCellRearrangementThreshold();
    for (typename VertexMesh<DIM,DIM>::NodeIterator node_iter_1 = p_mesh->GetNodeIteratorBegin();
         node_iter_1 != p_mesh->GetNodeIteratorEnd();
         ++node_iter_1)
    {
        if (node_iter_1->IsBoundaryNode())
        {
            continue;
        }
        // Not pre-filtered: the merges below change the mesh while this scan carries on.
        for (typename VertexMesh<DIM,DIM>::NodeIterator node_iter_2 = p_mesh->GetNodeIteratorBegin();
             node_iter_2 != p_mesh->GetNodeIteratorEnd();
             ++node_iter_2)
        {
            if (node_iter_2->IsBoundaryNode() && node_iter_2->rGetContainingElementIndices().size() == 1)
            {
                Node<DIM>* p_node_1 = p_mesh->GetNode(node_iter_1->GetIndex());
                Node<DIM>* p_node_2 = p_mesh->GetNode(node_iter_2->GetIndex());
                if (norm_2(p_mesh->GetVectorFromAtoB(p_node_1->rGetLocation(), p_node_2->rGetLocation())) < distanceBetweenVerteciesThreshold)
                {
                    p_mesh->PerformNodeMerge(p_node_1, p_node_2);
                    break;
                }
            }
        }
    }
    TimedReMeshBoundary(p_mesh);
    return false;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::CheckForVConfig(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here)
{
    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));

    bool ReCheck_Mesh = false;
    bool performed_edge_modifier = false;
    /*
    *        |                              |
    *        |                              |
    *  Cell  oB  Cell                 Cell  |  Cell
    *       /  \                            |
    *      /    \           ---->           |
    *   Ao|--rm--|oC                        oB
    *   /          \                        /\
    *  /            \                      /  \
    *
    *   rm = max seperation between vertex_A and vertex_C -> distanceBetweenVerteciesThreshold.
    *   if |R_vertex_A - R_vertex_C| <= rm, then we
    *   delete both vertex_A and Vertex_C and move vertex_B
    *   to their midpoint.
    */
    const double distanceBetweenVerteciesThreshold = 2.5*p_mesh->GetCellRearrangementThreshold();
    const double distanceToCommonVertexThreshold = 0.5; // must be greater than mMaxEdgeLength in VertexBoundaryRefinementModifier.cpp

    for (typename VertexMesh<DIM,DIM>::NodeIterator node_iter = p_mesh->GetNodeIteratorBegin();
         node_iter != p_mesh->GetNodeIteratorEnd();
         ++node_iter)
    {
        if (!node_iter->IsBoundaryNode() || node_iter->rGetContainingElementIndices().size() != 2)
        {
            continue;
        }

        const unsigned node_index = node_iter->GetIndex();
        const std::set<unsigned> node_neighbours = p_cell_population->GetNeighbouringNodeIndices(node_index);
        const c_vector<double, DIM>& r_node_iter = node_iter->rGetLocation();

        // Boundary neighbours that are in only one element and close to this node
        std::vector<Node<DIM>*> free_boundary_neighbours;
        unsigned num_boundary_neighbours = 0;
        for (std::set<unsigned>::const_iterator neighbour_iter = node_neighbours.begin();
             neighbour_iter != node_neighbours.end();
             ++neighbour_iter)
        {
            Node<DIM>* p_neighbour_node = p_mesh->GetNode(*neighbour_iter);
            if (p_neighbour_node->IsBoundaryNode())
            {
                num_boundary_neighbours++;
                if (p_neighbour_node->rGetContainingElementIndices().size() == 1
                    && norm_2(p_mesh->GetVectorFromAtoB(r_node_iter, p_neighbour_node->rGetLocation())) < distanceToCommonVertexThreshold)
                {
                    free_boundary_neighbours.push_back(p_neighbour_node);
                }
            }
        }

        if (free_boundary_neighbours.size() == 2)
        {
            Node<DIM>* p_neighbour_1 = free_boundary_neighbours[0];
            Node<DIM>* p_neighbour_2 = free_boundary_neighbours[1];
            if (norm_2(p_mesh->GetVectorFromAtoB(p_neighbour_1->rGetLocation(), p_neighbour_2->rGetLocation())) < distanceBetweenVerteciesThreshold)
            {
                p_mesh->PerformNodeMerge(p_neighbour_1, p_neighbour_2);
                p_neighbour_1->SetAsBoundaryNode(true);
                performed_edge_modifier = true;
                break;
            }
        }
        else if (free_boundary_neighbours.size() == 4 && num_boundary_neighbours == node_neighbours.size())
        {
            // Pairs tried in the original order: 12, 13, 14, 23, 24, 34
            static const unsigned pairs[6][2] = {{0,1}, {0,2}, {0,3}, {1,2}, {1,3}, {2,3}};
            for (unsigned k = 0; k < 6; ++k)
            {
                Node<DIM>* p_a = free_boundary_neighbours[pairs[k][0]];
                Node<DIM>* p_b = free_boundary_neighbours[pairs[k][1]];
                if (norm_2(p_mesh->GetVectorFromAtoB(p_a->rGetLocation(), p_b->rGetLocation())) < distanceBetweenVerteciesThreshold)
                {
                    p_mesh->PerformNodeMerge(p_a, p_b);
                    free_boundary_neighbours[0]->SetAsBoundaryNode(true); // NB (kept as original): always neighbour 1
                    performed_edge_modifier = true;
                    break;
                }
            }
            if (performed_edge_modifier)
            {
                break;
            }
        }
    }

    if (performed_edge_modifier)
    {
        ReCheck_Mesh = true;
        TimedReMeshBoundary(p_mesh);
    }
    return ReCheck_Mesh;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::CheckFor3NodeVoids(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here, unsigned& rNodeIndex)
{
    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));

    bool performed_edge_modifier = false;
    bool stop_scan = false;

    /*          \             /
    *            \   (Cell)  /
    *             o---------o
    *              \       /
    *               \ (v) /
    *                \   /
    *     (Cell)       o     (Cell)
    *                /   \
    *               /     \
    *         -----o  (v)  o-----
    */
    // Try to close the void between p_node and its neighbours p_a, p_b
    auto try_remove_void = [&](Node<DIM>* p_node, Node<DIM>* p_a, Node<DIM>* p_b)
    {
        const std::set<unsigned>& r_elems_a = p_a->rGetContainingElementIndices();
        const std::set<unsigned>& r_elems_b = p_b->rGetContainingElementIndices();
        if (NumCommonIndices(r_elems_a, r_elems_b) == 1 && r_elems_a.size() == 2 && r_elems_b.size() == 2)
        {
            // CHANGED: the original (3,2) case also set performed_edge_modifier = true here, reporting a change
            // even when Remove3NodeVoid did nothing. With resumable sweeps that would never let a sweep finish
            // clean, so now only a real change is reported, as in the other two cases.
            performed_edge_modifier = Remove3NodeVoid(performed_edge_modifier, p_node->GetIndex(), p_a, p_b, p_cell_population, p_mesh);
            if (performed_edge_modifier)
            {
                if (p_a->IsDeleted() && p_b->IsDeleted())
                {
                    p_node->SetAsBoundaryNode(true);
                }
                else if (p_node->IsDeleted() && p_b->IsDeleted())
                {
                    p_a->SetAsBoundaryNode(true);
                }
                else if (p_node->IsDeleted() && p_a->IsDeleted())
                {
                    p_b->SetAsBoundaryNode(true);
                }
            }
        }
    };

    for (unsigned node_index = rNodeIndex; node_index < p_mesh->GetNumAllNodes(); ++node_index)
    {
        Node<DIM>* p_node = p_mesh->GetNode(node_index);
        if (p_node->IsDeleted())
        {
            continue;
        }
        if (!p_node->IsBoundaryNode() || p_node->rGetContainingElementIndices().size() < 2)
        {
            continue;
        }

        const std::set<unsigned> node_neighbours = p_cell_population->GetNeighbouringNodeIndices(node_index);

        if (node_neighbours.size() == 3)
        {
            unsigned idx[3];
            Node<DIM>* p_nbr[3];
            std::set<unsigned>::const_iterator neigh_it = node_neighbours.begin();
            for (unsigned i = 0; i < 3; ++i, ++neigh_it)
            {
                idx[i] = *neigh_it;
                p_nbr[i] = p_mesh->GetNode(idx[i]);
            }

            // Neighbour sets are only computed if a pair of boundary neighbours needs checking
            LazyNeighbourSets<DIM> neighbours_of(p_cell_population);
            auto mutual_neighbours = [&](unsigned i, unsigned j)
            {
                return neighbours_of.IsNeighbour(idx[i], idx[j]) && neighbours_of.IsNeighbour(idx[j], idx[i]);
            };

            if (p_nbr[0]->IsBoundaryNode() && p_nbr[1]->IsBoundaryNode() && mutual_neighbours(0, 1))
            {
                try_remove_void(p_node, p_nbr[0], p_nbr[1]);
            }
            else if (p_nbr[2]->IsBoundaryNode() && p_nbr[1]->IsBoundaryNode() && mutual_neighbours(2, 1))
            {
                try_remove_void(p_node, p_nbr[2], p_nbr[1]);
            }
            else if (p_nbr[0]->IsBoundaryNode() && p_nbr[2]->IsBoundaryNode() && mutual_neighbours(0, 2))
            {
                try_remove_void(p_node, p_nbr[0], p_nbr[2]);
            }
        }
        else if (node_neighbours.size() == 4)
        {
            Node<DIM>* p_nbr[4];
            std::set<unsigned>::const_iterator neigh_it = node_neighbours.begin();
            for (unsigned i = 0; i < 4; ++i, ++neigh_it)
            {
                p_nbr[i] = p_mesh->GetNode(*neigh_it);
            }

            // Pairs tried in the original order: 12, 13, 14, 23, 24, 34. Only the first pair that
            // passes the outer test is considered (else-if chain).
            static const unsigned pairs[6][2] = {{0,1}, {0,2}, {0,3}, {1,2}, {1,3}, {2,3}};
            for (unsigned k = 0; k < 6; ++k)
            {
                Node<DIM>* p_a = p_nbr[pairs[k][0]];
                Node<DIM>* p_b = p_nbr[pairs[k][1]];
                const std::set<unsigned>& r_elems_a = p_a->rGetContainingElementIndices();
                const std::set<unsigned>& r_elems_b = p_b->rGetContainingElementIndices();
                if (p_a->IsBoundaryNode() && p_b->IsBoundaryNode() && NumCommonIndices(r_elems_a, r_elems_b) == 1)
                {
                    if (r_elems_a.size() == 2 && r_elems_b.size() == 2)
                    {
                        performed_edge_modifier = Remove3NodeVoid(performed_edge_modifier, node_index, p_a, p_b, p_cell_population, p_mesh);
                        // NB (kept as original): the scan stops here even if nothing was removed
                        stop_scan = true;
                    }
                    break;
                }
            }
        }

        if (performed_edge_modifier)
        {
            rNodeIndex = node_index;
            return true;
        }
        if (stop_scan)
        {
            // NB (kept as original): ends this scan with no change reported
            return false;
        }
    }

    return false;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::RemoveFreeBoundedNode(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here)
{
    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));
    bool performed_edge_modifier = false;
    bool ReCheck_Mesh = false;
    for (typename VertexMesh<DIM,DIM>::NodeIterator node_iter = p_mesh->GetNodeIteratorBegin();
         node_iter != p_mesh->GetNodeIteratorEnd();
         ++node_iter)
    {
        if (node_iter->rGetContainingElementIndices().size() != 1)
        {
            continue;
        }

        const unsigned node_index = node_iter->GetIndex();
        const std::set<unsigned> node_neighbours = p_cell_population->GetNeighbouringNodeIndices(node_index);
        if (node_neighbours.size() != 2)
        {
            continue;
        }

        std::set<unsigned>::const_iterator neigh_it = node_neighbours.begin();
        const unsigned node_neighbour_1 = *neigh_it;
        ++neigh_it;
        const unsigned node_neighbour_2 = *neigh_it;

        Node<DIM>* p_neighbour_node_1 = p_mesh->GetNode(node_neighbour_1);
        Node<DIM>* p_neighbour_node_2 = p_mesh->GetNode(node_neighbour_2);

        const std::set<unsigned>& r_elems_1 = p_neighbour_node_1->rGetContainingElementIndices();
        const std::set<unsigned>& r_elems_2 = p_neighbour_node_2->rGetContainingElementIndices();

        if (r_elems_1.size() >= 2 && r_elems_2.size() >= 2 && NumCommonIndices(r_elems_1, r_elems_2) == 2)
        {
            LazyNeighbourSets<DIM> neighbours_of(p_cell_population);
            if (neighbours_of.IsNeighbour(node_neighbour_1, node_neighbour_2) && neighbours_of.IsNeighbour(node_neighbour_2, node_neighbour_1))
            {
                Node<DIM>* p_node = p_mesh->GetNode(node_index);
                const c_vector<double, DIM> node_location = p_neighbour_node_1->rGetLocation(); // copy: restored after the merge
                p_mesh->PerformNodeMerge(p_neighbour_node_1, p_node);
                p_neighbour_node_1->rGetModifiableLocation() = node_location;
                performed_edge_modifier = true;
                break;
            }
        }
    }
    if (performed_edge_modifier)
    {
        ReCheck_Mesh = true;
        TimedReMeshBoundary(p_mesh);
    }

    return ReCheck_Mesh;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::CleanUpRogueNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here)
{
    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));

    for (typename VertexMesh<DIM,DIM>::NodeIterator node_iter = p_mesh->GetNodeIteratorBegin();
         node_iter != p_mesh->GetNodeIteratorEnd();
         ++node_iter)
    {
        bool is_boundary = false;

        const std::set<unsigned>& r_containing_element_indices = node_iter->rGetContainingElementIndices();
        if (r_containing_element_indices.size() == 1)
        {
            is_boundary = true;
        }
        else if (r_containing_element_indices.size() >= 2)
        {
            // More neighbours than elements means there is a gap (the outside) somewhere around this node
            const std::set<unsigned> node_neighbours = p_cell_population->GetNeighbouringNodeIndices(node_iter->GetIndex());
            if (node_neighbours.size() > r_containing_element_indices.size())
            {
                is_boundary = true;
            }
        }

        node_iter->SetAsBoundaryNode(is_boundary);
    }

    return false;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::CheckForInternalNode(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here, unsigned& rNodeIndex)
{
    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));

    // Might have this sometimes due to boundary node mislabelling...
    /*
    *   --------o---------
    *           |
    *  (Cell)   o   (Cell)
    *           |
    *           |
    *   --------o----------
    *           |
    */
    // i.e. a node in the middle of an edge between two cells
    for (unsigned node_index = rNodeIndex; node_index < p_mesh->GetNumAllNodes(); ++node_index)
    {
        Node<DIM>* p_node = p_mesh->GetNode(node_index);
        if (p_node->IsDeleted())
        {
            continue;
        }

        const std::set<unsigned>& r_containing_element_indices = p_node->rGetContainingElementIndices();
        if (r_containing_element_indices.size() != 2)
        {
            continue;
        }

        const std::set<unsigned> node_neighbours = p_cell_population->GetNeighbouringNodeIndices(node_index);
        if (node_neighbours.size() != 2)
        {
            continue;
        }

        std::set<unsigned>::const_iterator neigh_it = node_neighbours.begin();
        const unsigned node_neighbour_1 = *neigh_it;
        ++neigh_it;
        const unsigned node_neighbour_2 = *neigh_it;

        Node<DIM>* p_neighbour_node_1 = p_mesh->GetNode(node_neighbour_1);
        Node<DIM>* p_neighbour_node_2 = p_mesh->GetNode(node_neighbour_2);

        const std::set<unsigned>& r_elems_1 = p_neighbour_node_1->rGetContainingElementIndices();
        const std::set<unsigned>& r_elems_2 = p_neighbour_node_2->rGetContainingElementIndices();

        if (r_elems_1.size() >= 2 && r_elems_2.size() >= 2 && NumCommonIndices(r_elems_1, r_elems_2) >= 2)
        {
            // Read both element indices first: DeleteNode() changes this node's element set
            std::set<unsigned>::const_iterator elem_it = r_containing_element_indices.begin();
            const unsigned elem_index_1 = *elem_it;
            ++elem_it;
            const unsigned elem_index_2 = *elem_it;

            VertexElement<DIM,DIM>* p_element_1 = p_mesh->GetElement(elem_index_1);
            p_element_1->DeleteNode(p_element_1->GetNodeLocalIndex(node_index));

            VertexElement<DIM,DIM>* p_element_2 = p_mesh->GetElement(elem_index_2);
            p_element_2->DeleteNode(p_element_2->GetNodeLocalIndex(node_index));

            p_mesh->DeleteNodePriorToReMesh(node_index);

            // Check if the boundary nodes need relabelling (neighbour 1 first, then 2, as before)
            if (p_neighbour_node_1->IsBoundaryNode())
            {
                RelabelNeighbourAfterInternalNodeDeletion(p_neighbour_node_1, node_index, p_cell_population, p_mesh);
            }
            if (p_neighbour_node_2->IsBoundaryNode())
            {
                RelabelNeighbourAfterInternalNodeDeletion(p_neighbour_node_2, node_index, p_cell_population, p_mesh);
            }
            rNodeIndex = node_index;
            return true;
        }
    }

    return false;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::CheckForNodeEdgeInt(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here, unsigned& rNodeIndex)
{
    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));

    bool performed_edge_modifier = false;

    const double mDistanceFromNodeToEdge = 2.5*p_mesh->GetCellRearrangementThreshold();
    const double mDistanceFromNodeToNodeCheck = 1.0*mMaxEdgeLength;

    /*  | (v) |                       |(v)|
    *   oD    oB                      oD  oB
    *    \    |  Cell                   \ |  Cell
    *     \   |                   Cell   \|
    * Cell \  |                    _______oA
    * _____Ao |         ---->             |
    *         |                           |
    *    (v)  |                       (v) |
    *         oC                          oC
    */
    // push a node into an edge of a neighbouring cell...

    // Both loops only ever look at boundary nodes, and nothing in the mesh changes until the first
    // modification (after which we stop). So collect the boundary nodes once, in node index order,
    // instead of scanning every node in the inner loop. The outer loop (node 1) resumes from
    // rNodeIndex.
    std::vector<Node<DIM>*> boundary_nodes;
    boundary_nodes.reserve(p_mesh->GetNumNodes());
    for (typename VertexMesh<DIM,DIM>::NodeIterator node_iter = p_mesh->GetNodeIteratorBegin();
         node_iter != p_mesh->GetNodeIteratorEnd();
         ++node_iter)
    {
        if (node_iter->IsBoundaryNode())
        {
            boundary_nodes.push_back(&(*node_iter));
        }
    }

    /*
     * Spatial grid: node 2 only matters if it is closer than mDistanceFromNodeToNodeCheck to node 1,
     * so only check boundary nodes in node 1's grid cell and the neighbouring cells. The cells are 1%
     * wider than that distance, so no close node is missed. Candidates are checked in node index order,
     * as the all-pairs loop did, so the same node 2 is found and the results are identical.
     * Falls back to checking all pairs if switched off, or on a periodic mesh (wrapped distances).
     */
    NodeGrid<DIM> grid;
    const bool use_grid = mUseSpatialGrid
        && HasPlainDistances(p_mesh, boundary_nodes)
        && grid.Build(boundary_nodes, 1.01 * mDistanceFromNodeToNodeCheck);
    std::vector<unsigned> candidates;   // positions in boundary_nodes, ascending

    for (unsigned i = 0; i < boundary_nodes.size() && !performed_edge_modifier; ++i)
    {
        Node<DIM>* p_node_1 = boundary_nodes[i];
        const unsigned node_1_index = p_node_1->GetIndex();
        if (node_1_index < rNodeIndex)
        {
            continue;
        }

        const std::set<unsigned>& r_elems_1 = p_node_1->rGetContainingElementIndices();
        if (r_elems_1.empty())
        {
            continue;
        }

        const unsigned elem_index_1 = *r_elems_1.begin();
        const c_vector<double, DIM>& r_node_1 = p_node_1->rGetLocation();

        if (use_grid)
        {
            grid.GetCandidates(r_node_1, candidates);
        }
        const unsigned num_candidates = use_grid ? candidates.size() : boundary_nodes.size();

        for (unsigned c = 0; c < num_candidates && !performed_edge_modifier; ++c)
        {
            const unsigned j = use_grid ? candidates[c] : c;
            Node<DIM>* p_node_2 = boundary_nodes[j];
            const unsigned node_2_index = p_node_2->GetIndex();
            if (node_1_index == node_2_index)
            {
                continue;
            }

            // Make sure node 2 is not in node 1's (first) element
            const std::set<unsigned>& r_elems_2 = p_node_2->rGetContainingElementIndices();
            if (r_elems_2.find(elem_index_1) != r_elems_2.end())
            {
                continue;
            }

            // 1 and 2 are close, check if 1 is close to the edge of node 2 and its neighbours
            const c_vector<double, DIM>& r_node_2 = p_node_2->rGetLocation();
            const double distance_1_to_2 = norm_2(p_mesh->GetVectorFromAtoB(r_node_1, r_node_2));
            if (!(distance_1_to_2 < mDistanceFromNodeToNodeCheck))
            {
                continue;
            }

            const std::set<unsigned> node_2_neighbours = p_cell_population->GetNeighbouringNodeIndices(node_2_index);

            for (std::set<unsigned>::const_iterator neighbour_iter = node_2_neighbours.begin();
                 neighbour_iter != node_2_neighbours.end();
                 ++neighbour_iter)
            {
                const unsigned neighbour_index = *neighbour_iter;
                Node<DIM>* p_neighbour_node = p_mesh->GetNode(neighbour_index);

                if (!p_neighbour_node->IsBoundaryNode() || neighbour_index == node_1_index)
                {
                    continue;
                }

                const c_vector<double, DIM>& r_neighbour = p_neighbour_node->rGetLocation();
                const double distance_to_edge = DistanceToEdgeFromPoint(r_neighbour, r_node_2, r_node_1);
                const double length_of_edge = norm_2(p_mesh->GetVectorFromAtoB(r_node_2, r_neighbour));

                if (distance_to_edge < mDistanceFromNodeToEdge
                    && norm_2(p_mesh->GetVectorFromAtoB(r_node_1, r_neighbour)) < length_of_edge
                    && distance_1_to_2 < length_of_edge)
                {
                    Node<DIM>* p_neighbour_1 = p_mesh->GetNode(node_1_index);

                    // Add node 1 into the edge (node 2 -- neighbour) of every element that has that edge
                    const std::vector<unsigned> shared_elements = CommonIndices(
                        p_node_2->rGetContainingElementIndices(), p_neighbour_node->rGetContainingElementIndices());

                    const unsigned node_A_index = node_2_index;
                    const unsigned node_B_index = neighbour_index;
                    for (unsigned k = 0; k < shared_elements.size(); ++k)
                    {
                        VertexElement<DIM, DIM>* p_element = p_mesh->GetElement(shared_elements[k]);

                        // Find which node has the lower local index in this element
                        const unsigned local_indexA = p_element->GetNodeLocalIndex(node_A_index);
                        const unsigned local_indexB = p_element->GetNodeLocalIndex(node_B_index);

                        unsigned index = local_indexB;

                        // If node B has a higher index then use node A's index...
                        if (local_indexB > local_indexA)
                        {
                            index = local_indexA;

                            // ...unless nodes A and B share the element's last edge
                            if ((local_indexA == 0) && (local_indexB == p_element->GetNumNodes()-1))
                            {
                                index = local_indexB;
                            }
                        }
                        else if ((local_indexB == 0) && (local_indexA == p_element->GetNumNodes()-1))
                        {
                            // ...otherwise use node B's index, unless nodes A and B share the element's last edge
                            index = local_indexA;
                        }

                        p_element->AddNode(p_neighbour_1, index);
                        performed_edge_modifier = true;
                        rNodeIndex = node_1_index;
                    }

                    if (performed_edge_modifier)
                    {
                        break;
                    }
                }
            }
        }
    }

    return performed_edge_modifier;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::PerformBoundaryT3(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here, unsigned& rNodeIndex)
{
    // This is a method to ensure that a boundary node is not contained in three elements.

    // So we have a boundary node contained in three elements, which is not allowed. We need to perform a T3 transition to fix this.
    // To do so, we will add a new node to the element that is shared with the other two elements. The outer two elements will share this node,
    // and it will be an internal node. The original node will be a boundary node and no longer belong to the middle element.

    // We have this:
    /*
    *     \ (Cell) /
    *      \      /
    *       \   /
    *        \ /
    * (Cell)  o  (Cell)
    *       /   \
    *      / (v) \
    * ----o       o -----

              |
              v

    *     \ (Cell) /
    *      \      /
    *       \   /
    *        \ /
    * (Cell)  o  (Cell)
    *       /   \
    *       o    o
    *      / (v)  \
    * ----o        o -----
    *
              |
              v

    *     \ (Cell) /
    *      \      /
    *       \   /
    *        \ /
    * (Cell)  o  (Cell)
    *         |
    *         o
    *       /(v)\
    * ----o       o -----
    */

    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));

    bool performed_edge_modifier = false;

    if (DIM == 2)
    {
        // Bound fixed at the start: a T3 adds a node, but the scan stops straight after
        const unsigned num_all_nodes = p_mesh->GetNumAllNodes();
        for (unsigned node_index = rNodeIndex; node_index < num_all_nodes; ++node_index)
        {
            Node<DIM>* p_node = p_mesh->GetNode(node_index);
            if (p_node->IsDeleted() || !p_node->IsBoundaryNode())
            {
                continue;
            }

            const std::set<unsigned>& r_containing_elem_indices = p_node->rGetContainingElementIndices();
            if (r_containing_elem_indices.size() != 3)
            {
                continue;
            }


            // Collect the 3 containing elements
            std::set<unsigned>::const_iterator elem_it = r_containing_elem_indices.begin();
            VertexElement<DIM, DIM>* elems[3];
            for (unsigned i = 0; i < 3; ++i, ++elem_it)
            {
                elems[i] = p_mesh->GetElement(*elem_it);
            }

            // Identify the middle element (whose adjacent edges at node_index are both shared with the other two elements)
            int middle_elem_idx = -1;
            unsigned left_elem_idx = 0;
            unsigned right_elem_idx = 0;

            for (unsigned i = 0; i < 3; ++i)
            {
                const unsigned local_idx = elems[i]->GetNodeLocalIndex(node_index);
                const unsigned num_n = elems[i]->GetNumNodes();
                const unsigned prev_n = elems[i]->GetNodeGlobalIndex((local_idx + num_n - 1) % num_n);
                const unsigned next_n = elems[i]->GetNodeGlobalIndex((local_idx + 1) % num_n);

                const unsigned other1 = (i + 1) % 3;
                const unsigned other2 = (i + 2) % 3;

                const bool prev_in_other1 = (elems[other1]->GetNodeLocalIndex(prev_n) != UINT_MAX);
                const bool prev_in_other2 = (elems[other2]->GetNodeLocalIndex(prev_n) != UINT_MAX);
                const bool next_in_other1 = (elems[other1]->GetNodeLocalIndex(next_n) != UINT_MAX);
                const bool next_in_other2 = (elems[other2]->GetNodeLocalIndex(next_n) != UINT_MAX);

                if ((prev_in_other1 && next_in_other2) || (prev_in_other2 && next_in_other1))
                {
                    middle_elem_idx = i;
                    if (prev_in_other1)
                    {
                        left_elem_idx = other1;
                        right_elem_idx = other2;
                    }
                    else
                    {
                        left_elem_idx = other2;
                        right_elem_idx = other1;
                    }
                    performed_edge_modifier = true;
                    break;
                }
            }

            if (middle_elem_idx != -1)
            {
                VertexElement<DIM, DIM>* p_elem_middle = elems[middle_elem_idx];
                VertexElement<DIM, DIM>* p_elem_left = elems[left_elem_idx];
                VertexElement<DIM, DIM>* p_elem_right = elems[right_elem_idx];

                const unsigned local_mid = p_elem_middle->GetNodeLocalIndex(node_index);
                const unsigned num_mid = p_elem_middle->GetNumNodes();
                const unsigned n_mid_prev = p_elem_middle->GetNodeGlobalIndex((local_mid + num_mid - 1) % num_mid);
                const unsigned n_mid_next = p_elem_middle->GetNodeGlobalIndex((local_mid + 1) % num_mid);

                unsigned n_mid_left = n_mid_prev;
                unsigned n_mid_right = n_mid_next;
                if (p_elem_left->GetNodeLocalIndex(n_mid_left) == UINT_MAX)
                {
                    std::swap(n_mid_left, n_mid_right);
                }

                const c_vector<double, DIM> r_node = p_node->rGetLocation();
                const c_vector<double, DIM> centroid_middle = p_mesh->GetCentroidOfElement(p_elem_middle->GetIndex());
                const c_vector<double, DIM> vec_to_centroid = p_mesh->GetVectorFromAtoB(r_node, centroid_middle);
                const double norm_vec = norm_2(vec_to_centroid);

                c_vector<double, DIM> r_new_location = r_node;
                if (norm_vec > 1e-6)
                {
                    r_new_location += (vec_to_centroid / norm_vec) * (0.25 * mMinEdgeLength);
                }

                // Create new internal node
                const unsigned new_node_index = p_mesh->AddNode(new Node<DIM>(p_mesh->GetNumNodes(), r_new_location, false));
                Node<DIM>* p_new_node = p_mesh->GetNode(new_node_index);
                p_new_node->SetAsBoundaryNode(false);

                // Attribute containers are required by simulation force calculations and mesh writers
                p_new_node->ClearAppliedForce();
                if (p_node->HasNodeAttributes())
                {
                    p_new_node->SetRadius(p_node->GetRadius());
                    p_new_node->SetRegion(p_node->GetRegion());
                    p_new_node->SetIsParticle(p_node->IsParticle());

                    for (unsigned i = 0; i < p_node->GetNumNodeAttributes(); i++)
                    {
                        p_new_node->AddNodeAttribute(p_node->rGetNodeAttributes()[i]);
                    }
                }

                // Replace p_node with p_new_node in middle element
                p_elem_middle->ReplaceNode(p_node, p_new_node);

                // Insert p_new_node into p_elem next to n_target, on its edge with node_index
                auto AddNodeBetween = [&](VertexElement<DIM, DIM>* p_elem, unsigned n_target)
                {
                    const unsigned idx_node = p_elem->GetNodeLocalIndex(node_index);
                    const unsigned idx_target = p_elem->GetNodeLocalIndex(n_target);
                    const unsigned num_n = p_elem->GetNumNodes();
                    unsigned insert_idx = idx_node;
                    if ((idx_node + 1) % num_n == idx_target)
                    {
                        insert_idx = idx_node;
                    }
                    else if ((idx_target + 1) % num_n == idx_node)
                    {
                        insert_idx = idx_target;
                    }
                    p_elem->AddNode(p_new_node, insert_idx);
                };

                AddNodeBetween(p_elem_left, n_mid_left);
                AddNodeBetween(p_elem_right, n_mid_right);

                p_node->SetAsBoundaryNode(true);

                performed_edge_modifier = true;
                rNodeIndex = node_index;
                break;
            }
        }
    }

    return performed_edge_modifier;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::CheckT3Distrupt(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here)
{
    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));

    bool ReCheck_Mesh = false;
    bool performed_edge_modifier = false;

    const double distanceBetweenVerteciesThreshold_2 = 1.25*p_mesh->GetCellRearrangementThreshold();

    // Boundary nodes in exactly two elements. Only node positions change below, so this list stays valid.
    std::vector<Node<DIM>*> candidates;
    for (typename VertexMesh<DIM,DIM>::NodeIterator node_iter = p_mesh->GetNodeIteratorBegin();
         node_iter != p_mesh->GetNodeIteratorEnd();
         ++node_iter)
    {
        if (node_iter->IsBoundaryNode() && node_iter->rGetContainingElementIndices().size() == 2)
        {
            candidates.push_back(&(*node_iter));
        }
    }

    // NB (kept as original): the break only leaves the inner loop, so several pairs can be pushed apart in one call
    for (unsigned i = 0; i < candidates.size(); ++i)
    {
        Node<DIM>* p_node_1 = candidates[i];
        for (unsigned j = 0; j < candidates.size(); ++j)
        {
            Node<DIM>* p_node_2 = candidates[j];
            if (p_node_1->GetIndex() == p_node_2->GetIndex())
            {
                continue;
            }

            // Copies: the nodes are moved below
            const c_vector<double, DIM> r_node_1 = p_node_1->rGetLocation();
            const c_vector<double, DIM> r_node_2 = p_node_2->rGetLocation();

            if (norm_2(p_mesh->GetVectorFromAtoB(r_node_1, r_node_2)) < distanceBetweenVerteciesThreshold_2)
            {
                c_vector<double, DIM> r_node_12 = p_mesh->GetVectorFromAtoB(r_node_1, r_node_2);
                r_node_12 = r_node_12/norm_2(r_node_12);
                c_vector<double, DIM> r_orth_r_node_12 = zero_vector<double>(DIM);
                r_orth_r_node_12[0] = r_node_12[1];
                r_orth_r_node_12[1] = r_node_12[0];

                p_node_1->rGetModifiableLocation()[0] = r_node_1[0] + mMinEdgeLength*r_orth_r_node_12[0];
                p_node_1->rGetModifiableLocation()[1] = r_node_1[1] + mMinEdgeLength*r_orth_r_node_12[1];

                p_node_2->rGetModifiableLocation()[0] = r_node_2[0] - mMinEdgeLength*r_orth_r_node_12[0];
                p_node_2->rGetModifiableLocation()[1] = r_node_2[1] - mMinEdgeLength*r_orth_r_node_12[1];

                performed_edge_modifier = true;
                break;
            }
        }
    }

    if (performed_edge_modifier)
    {
        ReCheck_Mesh = true;
        TimedReMeshBoundary(p_mesh);
    }

    return ReCheck_Mesh;
}

template<unsigned DIM>
bool CurvedVertexEdgesModifierSimplified<DIM>::SmoothEdges(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here, unsigned& rNodeIndex)
{
    if (dynamic_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation) == nullptr)
    {
        EXCEPTION("CurvedVertexEdgesModifierSimplified is to be used with a VertexBasedCellPopulation only");
    }

    VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
    MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));

    // Only the void-removal stage was switched on in the original (the stitching, edge-intercept,
    // node-merge, internal-node and relabelling stages were all inside if(false)), so only it remains.
    bool ReCheck_Mesh = false;
    bool performed_edge_modifier = false;
    bool performed_edge_modifier_2 = false;

    for (unsigned node_index = rNodeIndex; node_index < p_mesh->GetNumAllNodes(); ++node_index)
    {
        Node<DIM>* p_node = p_mesh->GetNode(node_index);
        if (p_node->IsDeleted() || !p_node->IsBoundaryNode())
        {
            continue;
        }

        const std::set<unsigned>& r_containing_element_indices = p_node->rGetContainingElementIndices();

        if (r_containing_element_indices.size() == 2)
        {
            const std::set<unsigned> node_neighbours = p_cell_population->GetNeighbouringNodeIndices(node_index);

            if (node_neighbours.size() == 3)
            {
                std::set<unsigned>::const_iterator neigh_it = node_neighbours.begin();
                const unsigned node_neighbour_1 = *neigh_it;
                ++neigh_it;
                const unsigned node_neighbour_2 = *neigh_it;
                ++neigh_it;
                const unsigned node_neighbour_3 = *neigh_it;

                Node<DIM>* p_neighbour_node_1 = p_mesh->GetNode(node_neighbour_1);
                Node<DIM>* p_neighbour_node_2 = p_mesh->GetNode(node_neighbour_2);
                Node<DIM>* p_neighbour_node_3 = p_mesh->GetNode(node_neighbour_3);

                // IsNodeABNeighbours() results, computed at most once per node (the mesh does not
                // change between the checks below unless a void is removed, which ends them)
                LazyNeighbourSets<DIM> neighbours_of(p_cell_population);

                /*          \             /
                *            \   (Cell)  /
                *             o---------o
                *              \       /
                *               \ (v) /
                *                \   /
                *     (Cell)       o     (Cell)
                *                /   \
                *               /     \
                *         -----o  (v)  o-----
                */
                if (p_neighbour_node_1->IsBoundaryNode() && p_neighbour_node_2->IsBoundaryNode() && neighbours_of.IsNeighbour(node_neighbour_1, node_neighbour_2))
                {
                    performed_edge_modifier = Remove3NodeVoid(performed_edge_modifier, node_index, p_neighbour_node_1, p_neighbour_node_2, p_cell_population, p_mesh);
                }
                else if (p_neighbour_node_3->IsBoundaryNode() && p_neighbour_node_2->IsBoundaryNode() && neighbours_of.IsNeighbour(node_neighbour_3, node_neighbour_2))
                {
                    performed_edge_modifier = Remove3NodeVoid(performed_edge_modifier, node_index, p_neighbour_node_3, p_neighbour_node_2, p_cell_population, p_mesh);
                }
                else if (p_neighbour_node_1->IsBoundaryNode() && p_neighbour_node_3->IsBoundaryNode() && neighbours_of.IsNeighbour(node_neighbour_1, node_neighbour_3))
                {
                    performed_edge_modifier = Remove3NodeVoid(performed_edge_modifier, node_index, p_neighbour_node_1, p_neighbour_node_3, p_cell_population, p_mesh);
                }

                if (!performed_edge_modifier)
                {
                    /*          \    (Cell)   /
                    *            o-----o-----o
                    *             \         /
                    *              \       /
                    *               \ (v) /
                    *                \   /
                    *     (Cell)       o     (Cell)
                    *                /   \
                    *               /     \
                    *         -----o  (v)  o-----
                    */
                    if (p_neighbour_node_1->IsBoundaryNode() && p_neighbour_node_2->IsBoundaryNode() && !neighbours_of.IsNeighbour(node_neighbour_1, node_neighbour_2))
                    {
                        performed_edge_modifier_2 = Remove4NodeVoid(performed_edge_modifier_2, node_index, node_neighbour_1, node_neighbour_2, p_cell_population, p_mesh);
                    }
                    else if (p_neighbour_node_1->IsBoundaryNode() && p_neighbour_node_3->IsBoundaryNode() && !neighbours_of.IsNeighbour(node_neighbour_1, node_neighbour_3))
                    {
                        performed_edge_modifier_2 = Remove4NodeVoid(performed_edge_modifier_2, node_index, node_neighbour_1, node_neighbour_3, p_cell_population, p_mesh);
                    }
                    else if (p_neighbour_node_3->IsBoundaryNode() && p_neighbour_node_2->IsBoundaryNode() && !neighbours_of.IsNeighbour(node_neighbour_3, node_neighbour_2))
                    {
                        performed_edge_modifier_2 = Remove4NodeVoid(performed_edge_modifier_2, node_index, node_neighbour_3, node_neighbour_2, p_cell_population, p_mesh);
                    }
                }
            }
        }
        /*
        *     |
        *   --o------o
        *       \    |
        *        \   |
        *         \  |
        *          \ |
        *            o
        *            |
        */
        else if (r_containing_element_indices.size() == 1)
        {
            const std::set<unsigned> node_neighbours = p_cell_population->GetNeighbouringNodeIndices(node_index);

            if (node_neighbours.size() == 2)
            {
                std::set<unsigned>::const_iterator neigh_it = node_neighbours.begin();
                const unsigned node_neighbour_1 = *neigh_it;
                ++neigh_it;
                const unsigned node_neighbour_2 = *neigh_it;

                Node<DIM>* p_neighbour_node_1 = p_mesh->GetNode(node_neighbour_1);
                Node<DIM>* p_neighbour_node_2 = p_mesh->GetNode(node_neighbour_2);

                if (p_neighbour_node_1->IsBoundaryNode() && p_neighbour_node_2->IsBoundaryNode() && IsNodeABNeighbours(node_neighbour_1, node_neighbour_2, rCellPopulation))
                {
                    // Delete this node (read its element index before DeleteNode() changes the set)
                    const unsigned elem_index_1 = *r_containing_element_indices.begin();
                    VertexElement<DIM,DIM>* p_element_1 = p_mesh->GetElement(elem_index_1);
                    p_element_1->DeleteNode(p_element_1->GetNodeLocalIndex(node_index));
                    p_mesh->DeleteNodePriorToReMesh(node_index);

                    // Check if the boundary nodes need relabelling (both computed before either is changed)
                    const std::set<unsigned> node_neighbours_1 = p_cell_population->GetNeighbouringNodeIndices(node_neighbour_1);
                    bool is_neighbour_node_1_boundary = false;
                    unsigned numb_boundary_neighs_1 = 0;
                    for (std::set<unsigned>::const_iterator neighbour_iter = node_neighbours_1.begin();
                         neighbour_iter != node_neighbours_1.end();
                         ++neighbour_iter)
                    {
                        const unsigned node_neigh_index = *neighbour_iter;
                        Node<DIM>* p_node_iter = p_mesh->GetNode(node_neigh_index);
                        if (p_node_iter->IsBoundaryNode())
                        {
                            numb_boundary_neighs_1++;
                            if (node_neigh_index != node_index && p_node_iter->rGetContainingElementIndices().size() == 1)
                            {
                                is_neighbour_node_1_boundary = true;
                            }
                        }
                    }
                    if (!is_neighbour_node_1_boundary && numb_boundary_neighs_1 == node_neighbours_1.size())
                    {
                        is_neighbour_node_1_boundary = true;
                    }

                    const std::set<unsigned> node_neighbours_2 = p_cell_population->GetNeighbouringNodeIndices(node_neighbour_2);
                    bool is_neighbour_node_2_boundary = false;
                    unsigned numb_boundary_neighs_2 = 0;
                    for (std::set<unsigned>::const_iterator neighbour_iter = node_neighbours_2.begin();
                         neighbour_iter != node_neighbours_2.end();
                         ++neighbour_iter)
                    {
                        const unsigned node_neigh_index = *neighbour_iter;
                        Node<DIM>* p_node_iter = p_mesh->GetNode(node_neigh_index);
                        if (p_node_iter->IsBoundaryNode())
                        {
                            numb_boundary_neighs_2++;
                            if (node_neigh_index != node_index && p_node_iter->rGetContainingElementIndices().size() == 1)
                            {
                                is_neighbour_node_2_boundary = true;
                            }
                        }
                    }
                    // NB (kept as original): compares with node_neighbours_1.size(), not node_neighbours_2.size()
                    if (!is_neighbour_node_2_boundary && numb_boundary_neighs_2 == node_neighbours_1.size())
                    {
                        is_neighbour_node_2_boundary = true;
                    }

                    p_neighbour_node_1->SetAsBoundaryNode(is_neighbour_node_1_boundary);
                    p_neighbour_node_2->SetAsBoundaryNode(is_neighbour_node_2_boundary);

                    performed_edge_modifier = true;
                }
            }
        }

        if (performed_edge_modifier || performed_edge_modifier_2)
        {
            rNodeIndex = node_index;
            break;
        }
    }

    if (performed_edge_modifier || performed_edge_modifier_2)
    {
        ReCheck_Mesh = true;
        TimedReMeshBoundary(p_mesh);
    }

    return ReCheck_Mesh;
}

template<unsigned DIM>
void CurvedVertexEdgesModifierSimplified<DIM>::OutputSimulationModifierParameters(out_stream& rParamsFile)
{
    // Call method on direct parent class
    AbstractCellBasedSimulationModifier<DIM>::OutputSimulationModifierParameters(rParamsFile);
}

// Explicit instantiation
template class CurvedVertexEdgesModifierSimplified<1>;
template class CurvedVertexEdgesModifierSimplified<2>;
template class CurvedVertexEdgesModifierSimplified<3>;

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(CurvedVertexEdgesModifierSimplified)
