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

#ifndef CurvedVertexEdgesModifierSimplified_HPP_
#define CurvedVertexEdgesModifierSimplified_HPP_

#include "ChasteSerialization.hpp"
#include <boost/serialization/base_object.hpp>

#include "AbstractCellBasedSimulationModifier.hpp"
#include "VertexBasedCellPopulation.hpp"
#include "MutableMesh.hpp"

#include <chrono>
#include <iostream>
#include <string>
#include <vector>

/**
 * A modifier class which at each simulation time step removes nodes
 * that are only contained in one element.
 *
 * Only for use with VertexBasedCellPopulation.
 */
template<unsigned DIM>
class CurvedVertexEdgesModifierSimplified : public AbstractCellBasedSimulationModifier<DIM,DIM>
{
    /** Needed for serialization. */
    friend class boost::serialization::access;
    /**
     * Boost Serialization method for archiving/checkpointing.
     * Archives the object and its member variables.
     *
     * @param archive  The boost archive.
     * @param version  The current version of this class.
     */
    template<class Archive>
    void serialize(Archive & archive, const unsigned int version)
    {
        archive & boost::serialization::base_object<AbstractCellBasedSimulationModifier<DIM,DIM> >(*this);
        archive & mMaxEdgeLength;
        archive & mMinEdgeLength;
    }
    /**
     * The longest an edge can be.
     */
    double mMaxEdgeLength;

    /**
     * The smallest an edge can be.
     */
    double mMinEdgeLength;

    /*
     * Timing (not archived). Printed by PrintTimingReport(), which the destructor calls.
     */

    /** The steps that are timed separately (indices into mStepTimings). */
    enum TimedStep
    {
        REFINE_EDGES = 0,
        SMOOTH_EDGES,
        CHECK_3_NODE_VOIDS,
        PERFORM_BOUNDARY_T3,
        CHECK_NODE_EDGE_INT,
        CLEAR_FREE_INTERNAL_NODES,
        CHECK_INTERNAL_NODE,
        CLEAN_UP_ROGUE_NODES,
        NUM_TIMED_STEPS
    };

    /** Totals for one step. */
    struct StepTiming
    {
        std::string name;
        double seconds;              // time inside the step, excluding ReMeshBoundary() calls
        unsigned long long calls;    // number of calls (for resumable steps: number of partial scans)
        unsigned long long changes;  // calls that changed the mesh
        unsigned long long sweeps;   // full sweeps of the node list (resumable steps only)
    };

    /** Totals per step, indexed by TimedStep. */
    std::vector<StepTiming> mStepTimings;

    /** Time spent in, and number of, ReMeshBoundary() calls made by this modifier. */
    double mReMeshSeconds;
    unsigned long long mNumReMeshes;

    /** Time spent in UpdateAtEndOfTimeStep(), and in SetupSolve(). */
    double mModifierSeconds;
    double mSetupSolveSeconds;

    /** Time between calls of this modifier, i.e. the rest of each time step (forces, positions, population update, output, other modifiers). */
    double mOutsideSeconds;

    /** Number of calls to UpdateAtEndOfTimeStep(). */
    unsigned long long mNumTimeSteps;

    /** When this modifier last finished, to time the rest of the simulation. */
    std::chrono::steady_clock::time_point mLastModifierEnd;
    bool mHasLastModifierEnd;

    /** p_mesh->ReMeshBoundary(), timed and counted. */
    void TimedReMeshBoundary(MutableVertexMesh<DIM,DIM>* pMesh);

    /** Whether CheckForNodeEdgeInt() uses a spatial grid to find nearby nodes (default true; not archived). */
    bool mUseSpatialGrid;

    /** Whether the destructor prints the timing report (default false; not archived). */
    bool mPrintTimingReport;

public:

    /**
     * Print the timing report automatically when the modifier is destroyed (off by default).
     * PrintTimingReport() can still be called directly at any time.
     *
     * @param printTimingReport whether to print it
     */
    void SetPrintTimingReport(bool printTimingReport)
    {
        mPrintTimingReport = printTimingReport;
    }

    /**
     * Switch the spatial grid in CheckForNodeEdgeInt() on or off. Results are the same either way;
     * off checks every pair of boundary nodes (useful for comparing runs).
     *
     * @param useSpatialGrid whether to use the grid
     */
    void SetUseSpatialGrid(bool useSpatialGrid)
    {
        mUseSpatialGrid = useSpatialGrid;
    }

    /**
     * Print the timing summary collected so far (called automatically by the destructor).
     *
     * @param rOut the stream to print to
     */
    void PrintTimingReport(std::ostream& rOut) const;


    /**
     * Default constructor.
     */
    CurvedVertexEdgesModifierSimplified();

    /**
     * Destructor.
     */
    virtual ~CurvedVertexEdgesModifierSimplified();

    /**
     * Overridden UpdateAtEndOfTimeStep() method.
     *
     * Specify what to do in the simulation at the end of each time step.
     *
     * @param rCellPopulation reference to the cell population
     */
    virtual void UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation);

    /**
     * Overridden SetupSolve() method.
     *
     * Specify what to do in the simulation before the start of the time loop.
     *
     * @param rCellPopulation reference to the cell population
     * @param outputDirectory the output directory, relative to where Chaste output is stored
     */
    virtual void SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory);

    /**
     * Perpendicular distance from point P0 to the line through P1 and P2.
     * 2D only; returns 0 in other dimensions.
     * (Arguments are passed by const reference to avoid copying vectors.)
     */
    double DistanceToEdgeFromPoint(const c_vector<double, DIM>& rP1, const c_vector<double, DIM>& rP2, const c_vector<double, DIM>& rP0);

    /**
     * @return whether node_b is one of node_a's neighbouring nodes.
     */
    bool IsNodeABNeighbours( unsigned node_a,unsigned node_b, AbstractCellPopulation<DIM,DIM>& rCellPopulation );

    bool Remove3NodeVoid(bool performed_edge_modifier, unsigned node_index, Node<DIM>* p_neighbour_node_1, Node<DIM>* p_neighbour_node_2, VertexBasedCellPopulation<DIM>* p_cell_population, MutableVertexMesh<DIM,DIM>* p_mesh);

    bool Remove4NodeVoid(bool performed_edge_modifier, unsigned node_index, unsigned node_neighbour_1, unsigned node_neighbour_2, VertexBasedCellPopulation<DIM>* p_cell_population, MutableVertexMesh<DIM,DIM>* p_mesh);

    /**
     * Relabel a node as boundary/non-boundary after one of its neighbours (an internal node) has been deleted.
     *
     * @return whether pNeighbourNode was (re)labelled as a boundary node
     */
    bool RelabelNeighbourAfterInternalNodeDeletion(Node<DIM>* pNeighbourNode, unsigned deletedNodeIndex, VertexBasedCellPopulation<DIM>* p_cell_population, MutableVertexMesh<DIM,DIM>* p_mesh);

    /**
     * Helper methods that each tidy one kind of boundary configuration.
     * Each one stops after its first change and returns true if it changed the mesh.
     *
     * @param rCellPopulation reference to the cell population
     * @param numb_times_here which pass of UpdateAtEndOfTimeStep() this is
     */
    bool SmoothEdges(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here);
    bool CheckForVConfig(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here);
    bool CheckFor3NodeVoids(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here);
    bool CleanUpRogueNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here);
    bool CheckForInternalNode(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here);
    bool CheckForNodeEdgeInt(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here);
    bool CheckT3Distrupt(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here);
    bool PerformBoundaryT3(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here);
    bool DirtyHack(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here);
    bool ClearFreeInternalNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here);
    bool RemoveFreeBoundedNode(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here);
    bool RefineEdges(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here);

    /**
     * Resumable versions of the clean-up steps, used by UpdateAtEndOfTimeStep().
     * Each scans the nodes in index order starting from node rNodeIndex, stops at the first change
     * and returns true, with rNodeIndex set to the index of the node where the change was made.
     * Returns false if nothing from rNodeIndex to the end of the node list needed changing.
     * (The two-argument versions above do the same scan from node 0.)
     *
     * @param rCellPopulation reference to the cell population
     * @param numb_times_here which pass of UpdateAtEndOfTimeStep() this is
     * @param rNodeIndex in: node index to start from; out: node index where the change was made
     */
    bool SmoothEdges(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here, unsigned& rNodeIndex);
    bool CheckFor3NodeVoids(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here, unsigned& rNodeIndex);
    bool PerformBoundaryT3(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here, unsigned& rNodeIndex);
    bool CheckForNodeEdgeInt(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here, unsigned& rNodeIndex);
    bool ClearFreeInternalNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here, unsigned& rNodeIndex);
    bool CheckForInternalNode(AbstractCellPopulation<DIM,DIM>& rCellPopulation, unsigned numb_times_here, unsigned& rNodeIndex);

    /**
     * Overridden OutputSimulationModifierParameters() method.
     * Output any simulation modifier parameters to file.
     *
     * @param rParamsFile the file stream to which the parameters are output
     */
    void OutputSimulationModifierParameters(out_stream& rParamsFile);
};

#include "SerializationExportWrapper.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(CurvedVertexEdgesModifierSimplified)

#endif /*CurvedVertexEdgesModifierSimplified_HPP_*/
