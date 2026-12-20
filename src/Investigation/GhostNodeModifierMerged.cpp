/*

Copyright (c) 2005-2025, University of Oxford.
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

#include "GhostNodeModifierMerged.hpp"
#include "MeshBasedCellPopulationWithGhostNodes.hpp"
#include "Exception.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <set>
#include <unordered_map>
#include <vector>

namespace
{
/**
 * Uniform grid of 2D points, to find all points near a location without looping over every node.
 * Stores ids; callers check the exact distance.
 */
class PointGrid2d
{
public:
    explicit PointGrid2d(double cellSize)
        : mCellSize(std::max(cellSize, 1e-6))
    {
    }

    void Insert(unsigned id, double x, double y)
    {
        mCells[Key(CellOf(x), CellOf(y))].push_back(id);
    }

    /** Calls f(id) for every stored point in the grid cells overlapping the square of half-width radius. */
    template<class F>
    void ForEachNear(double x, double y, double radius, F f) const
    {
        int i0 = CellOf(x - radius), i1 = CellOf(x + radius);
        int j0 = CellOf(y - radius), j1 = CellOf(y + radius);
        for (int i = i0; i <= i1; ++i)
        {
            for (int j = j0; j <= j1; ++j)
            {
                std::unordered_map<unsigned long long, std::vector<unsigned> >::const_iterator it = mCells.find(Key(i, j));
                if (it != mCells.end())
                {
                    for (unsigned id : it->second)
                    {
                        f(id);
                    }
                }
            }
        }
    }

private:
    int CellOf(double v) const
    {
        return (int)std::floor(v / mCellSize);
    }

    static unsigned long long Key(int i, int j)
    {
        return (static_cast<unsigned long long>(static_cast<unsigned>(i)) << 32) | static_cast<unsigned>(j);
    }

    double mCellSize;
    std::unordered_map<unsigned long long, std::vector<unsigned> > mCells;
};

/** A real cell: mesh node index, position and radius. */
struct RealCell
{
    unsigned node_index;
    double x;
    double y;
    double radius;
};

/** Real cells of the population (with their "Radius" cell data), and the largest radius. */
template<unsigned DIM>
std::vector<RealCell> GetRealCells(MeshBasedCellPopulationWithGhostNodes<DIM>* pPopulation, double& rMaxRadius)
{
    std::vector<RealCell> cells;
    rMaxRadius = 0.0;
    for (typename AbstractCellPopulation<DIM>::Iterator cell_iter = pPopulation->Begin();
         cell_iter != pPopulation->End();
         ++cell_iter)
    {
        unsigned node_index = pPopulation->GetLocationIndexUsingCell(*cell_iter);
        const c_vector<double, DIM>& r_location = pPopulation->GetNode(node_index)->rGetLocation();
        double radius = cell_iter->GetCellData()->GetItem("Radius");
        cells.push_back(RealCell{node_index, r_location[0], r_location[1], radius});
        rMaxRadius = std::max(rMaxRadius, radius);
    }
    return cells;
}
} // namespace

template<unsigned DIM>
GhostNodeModifierMerged<DIM>::GhostNodeModifierMerged()
    : AbstractCellBasedSimulationModifier<DIM>(),
      mGhostDistanceFactor(2.0),
      mFarCornerFactor(1.5),
      mMinGhostSpacingFactor(1.0),
      mDensityRadius(1.0),
      mMaxNodesWithinDensityRadius(4)
{
}

template<unsigned DIM>
GhostNodeModifierMerged<DIM>::~GhostNodeModifierMerged()
{
}

template<unsigned DIM>
void GhostNodeModifierMerged<DIM>::SetGhostDistanceFactor(double factor)
{
    assert(factor > 0.0);
    mGhostDistanceFactor = factor;
}

template<unsigned DIM>
void GhostNodeModifierMerged<DIM>::SetFarCornerFactor(double factor)
{
    assert(factor > 0.0);
    mFarCornerFactor = factor;
}

template<unsigned DIM>
void GhostNodeModifierMerged<DIM>::SetMinGhostSpacingFactor(double factor)
{
    assert(factor >= 0.0);
    mMinGhostSpacingFactor = factor;
}

template<unsigned DIM>
void GhostNodeModifierMerged<DIM>::SetDensityRadius(double densityRadius)
{
    assert(densityRadius > 0.0);
    mDensityRadius = densityRadius;
}

template<unsigned DIM>
void GhostNodeModifierMerged<DIM>::SetMaxNodesWithinDensityRadius(unsigned maxNodes)
{
    mMaxNodesWithinDensityRadius = maxNodes;
}

template<unsigned DIM>
void GhostNodeModifierMerged<DIM>::UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    UpdateGhostNodes(rCellPopulation);
}

template<unsigned DIM>
void GhostNodeModifierMerged<DIM>::SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory)
{
    UpdateGhostNodes(rCellPopulation);
}

template<unsigned DIM>
void GhostNodeModifierMerged<DIM>::UpdateGhostNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    if (dynamic_cast<MeshBasedCellPopulationWithGhostNodes<DIM>*>(&rCellPopulation) == nullptr)
    {
        EXCEPTION("GhostNodeModifierMerged is only for MeshBasedCellPopulationWithGhostNodes");
    }
    if (DIM != 2)
    {
        EXCEPTION("GhostNodeModifierMerged is only implemented in 2D");
    }

    // Bring the Delaunay mesh up to date with the current node positions
    rCellPopulation.Update();

    // Steps 1-2: remove ghosts that touch no real cell; snap ghosts that are too close to one
    if (RemoveAndSnapGhostNodes(rCellPopulation))
    {
        rCellPopulation.Update();
    }

    // Step 3: add ghosts where a real cell's Voronoi cell is not cut off
    if (AddGhostNodes(rCellPopulation))
    {
        rCellPopulation.Update();
    }
}

template<unsigned DIM>
bool GhostNodeModifierMerged<DIM>::RemoveAndSnapGhostNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    MeshBasedCellPopulationWithGhostNodes<DIM>* p_population = static_cast<MeshBasedCellPopulationWithGhostNodes<DIM>*>(&rCellPopulation);

    double max_radius = 0.0;
    std::vector<RealCell> cells = GetRealCells(p_population, max_radius);
    double search_radius = mGhostDistanceFactor * max_radius;
    PointGrid2d real_grid(search_radius);
    for (unsigned k = 0; k < cells.size(); ++k)
    {
        real_grid.Insert(k, cells[k].x, cells[k].y);
    }

    bool changed = false;
    for (typename AbstractMesh<DIM, DIM>::NodeIterator node_iter = p_population->rGetMesh().GetNodeIteratorBegin();
         node_iter != p_population->rGetMesh().GetNodeIteratorEnd();
         ++node_iter)
    {
        unsigned node_index = node_iter->GetIndex();
        if (!p_population->IsGhostNode(node_index))
        {
            continue;
        }

        // Step 1: a ghost that is not a Delaunay neighbour of any real cell bounds no real cell's
        // Voronoi cell, so it is not needed
        bool touches_real_cell = false;
        for (unsigned neighbour_index : p_population->GetNeighbouringNodeIndices(node_index))
        {
            if (!p_population->IsGhostNode(neighbour_index))
            {
                touches_real_cell = true;
                break;
            }
        }
        if (!touches_real_cell)
        {
            p_population->RemoveGhostNode(node_index);
            changed = true;
            continue;
        }

        // Step 2: keep it at least mGhostDistanceFactor * r_j from every real cell j, moving it
        // straight out from the cell it is furthest inside. A few passes, as moving away from one
        // cell can bring it inside another; if that cannot be resolved the gap is too narrow for
        // a ghost and it is removed.
        double gx = node_iter->rGetLocation()[0];
        double gy = node_iter->rGetLocation()[1];
        bool moved = false;
        bool placeable = true;
        for (unsigned pass = 0; pass < 5; ++pass)
        {
            double worst_violation = 0.0;
            int worst = -1;
            real_grid.ForEachNear(gx, gy, search_radius, [&](unsigned k)
            {
                double violation = mGhostDistanceFactor*cells[k].radius - std::hypot(gx - cells[k].x, gy - cells[k].y);
                if (violation > worst_violation)
                {
                    worst_violation = violation;
                    worst = (int)k;
                }
            });
            if (worst < 0 || worst_violation <= 1e-9*max_radius)
            {
                placeable = true;
                break;
            }
            placeable = false;
            const RealCell& r_cell = cells[worst];
            double dx = gx - r_cell.x;
            double dy = gy - r_cell.y;
            double distance = std::hypot(dx, dy);
            if (distance < 1e-12)
            {
                break; // on top of the cell centre: no direction to move in
            }
            double target = mGhostDistanceFactor*r_cell.radius;
            gx = r_cell.x + dx*target/distance;
            gy = r_cell.y + dy*target/distance;
            moved = true;
        }

        if (!placeable)
        {
            p_population->RemoveGhostNode(node_index);
            changed = true;
        }
        else if (moved)
        {
            c_vector<double, DIM>& r_location = node_iter->rGetModifiableLocation();
            r_location[0] = gx;
            r_location[1] = gy;
            changed = true;
        }
    }
    return changed;
}

template<unsigned DIM>
bool GhostNodeModifierMerged<DIM>::AddGhostNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    MeshBasedCellPopulationWithGhostNodes<DIM>* p_population = static_cast<MeshBasedCellPopulationWithGhostNodes<DIM>*>(&rCellPopulation);
    MutableMesh<DIM, DIM>& r_mesh = p_population->rGetMesh();

    double max_radius = 0.0;
    std::vector<RealCell> cells = GetRealCells(p_population, max_radius);
    double real_search_radius = std::max(mGhostDistanceFactor*max_radius, mDensityRadius);
    PointGrid2d real_grid(real_search_radius);
    for (unsigned k = 0; k < cells.size(); ++k)
    {
        real_grid.Insert(k, cells[k].x, cells[k].y);
    }

    // Existing ghosts, plus the new ones as they are accepted
    std::vector<c_vector<double, 2> > ghosts;
    double ghost_search_radius = std::max(mMinGhostSpacingFactor*max_radius, mDensityRadius);
    PointGrid2d ghost_grid(ghost_search_radius);
    for (typename AbstractMesh<DIM, DIM>::NodeIterator node_iter = r_mesh.GetNodeIteratorBegin();
         node_iter != r_mesh.GetNodeIteratorEnd();
         ++node_iter)
    {
        if (p_population->IsGhostNode(node_iter->GetIndex()))
        {
            c_vector<double, 2> g;
            g[0] = node_iter->rGetLocation()[0];
            g[1] = node_iter->rGetLocation()[1];
            ghost_grid.Insert(ghosts.size(), g[0], g[1]);
            ghosts.push_back(g);
        }
    }
    unsigned num_existing_ghosts = ghosts.size();

    // Try to place a ghost at (gx, gy) for the cell of radius r; accept it if it is far enough
    // from every real cell and from other ghosts, and the local density is low enough
    auto try_add = [&](double gx, double gy, double r)
    {
        bool ok = true;
        unsigned nearby_nodes = 0;
        double density_radius_squared = mDensityRadius*mDensityRadius;
        real_grid.ForEachNear(gx, gy, real_search_radius, [&](unsigned k)
        {
            double distance = std::hypot(gx - cells[k].x, gy - cells[k].y);
            if (distance < mGhostDistanceFactor*cells[k].radius*(1.0 - 1e-9))
            {
                ok = false;
            }
            if (distance*distance < density_radius_squared)
            {
                nearby_nodes++;
            }
        });
        if (!ok)
        {
            return;
        }
        double min_spacing = mMinGhostSpacingFactor*r;
        ghost_grid.ForEachNear(gx, gy, ghost_search_radius, [&](unsigned k)
        {
            double distance = std::hypot(gx - ghosts[k][0], gy - ghosts[k][1]);
            if (distance < min_spacing)
            {
                ok = false;
            }
            if (distance*distance < density_radius_squared)
            {
                nearby_nodes++;
            }
        });
        if (!ok || nearby_nodes > mMaxNodesWithinDensityRadius)
        {
            return;
        }
        c_vector<double, 2> g;
        g[0] = gx;
        g[1] = gy;
        ghost_grid.Insert(ghosts.size(), gx, gy);
        ghosts.push_back(g);
    };

    for (const RealCell& r_cell : cells)
    {
        Node<DIM>* p_node = r_mesh.GetNode(r_cell.node_index);
        double place_distance = mGhostDistanceFactor*r_cell.radius;

        // Voronoi corners (circumcentres of the Delaunay triangles around the cell) that lie too far out
        for (unsigned elem_index : p_node->rGetContainingElementIndices())
        {
            Element<DIM, DIM>* p_element = r_mesh.GetElement(elem_index);
            const c_vector<double, DIM>& A = p_element->GetNode(0)->rGetLocation();
            const c_vector<double, DIM>& B = p_element->GetNode(1)->rGetLocation();
            const c_vector<double, DIM>& C = p_element->GetNode(2)->rGetLocation();
            double d = 2.0*(A[0]*(B[1]-C[1]) + B[0]*(C[1]-A[1]) + C[0]*(A[1]-B[1]));
            if (std::fabs(d) < 1e-12)
            {
                continue;
            }
            double a2 = A[0]*A[0] + A[1]*A[1];
            double b2 = B[0]*B[0] + B[1]*B[1];
            double c2 = C[0]*C[0] + C[1]*C[1];
            double cx = (a2*(B[1]-C[1]) + b2*(C[1]-A[1]) + c2*(A[1]-B[1])) / d;
            double cy = (a2*(C[0]-B[0]) + b2*(A[0]-C[0]) + c2*(B[0]-A[0])) / d;
            double dx = cx - r_cell.x;
            double dy = cy - r_cell.y;
            double reach = std::hypot(dx, dy);
            if (reach > mFarCornerFactor*r_cell.radius)
            {
                try_add(r_cell.x + dx*place_distance/reach, r_cell.y + dy*place_distance/reach, r_cell.radius);
            }
        }

        // A cell on the edge of the mesh has an unbounded Voronoi cell: add a ghost in the middle
        // of its open side (the largest angular gap between its neighbours)
        if (p_node->IsBoundaryNode())
        {
            std::vector<double> angles;
            for (unsigned neighbour_index : p_population->GetNeighbouringNodeIndices(r_cell.node_index))
            {
                const c_vector<double, DIM>& r_n = r_mesh.GetNode(neighbour_index)->rGetLocation();
                angles.push_back(std::atan2(r_n[1] - r_cell.y, r_n[0] - r_cell.x));
            }
            double open_direction = 0.0;
            if (!angles.empty())
            {
                std::sort(angles.begin(), angles.end());
                double largest_gap = -1.0;
                for (unsigned k = 0; k < angles.size(); ++k)
                {
                    double next = (k + 1 < angles.size()) ? angles[k+1] : angles[0] + 2.0*M_PI;
                    if (next - angles[k] > largest_gap)
                    {
                        largest_gap = next - angles[k];
                        open_direction = angles[k] + 0.5*largest_gap;
                    }
                }
            }
            try_add(r_cell.x + place_distance*std::cos(open_direction),
                    r_cell.y + place_distance*std::sin(open_direction), r_cell.radius);
        }
    }

    // Add the accepted ghosts to the mesh and mark them as ghosts
    for (unsigned k = num_existing_ghosts; k < ghosts.size(); ++k)
    {
        c_vector<double, DIM> location = zero_vector<double>(DIM);
        location[0] = ghosts[k][0];
        location[1] = ghosts[k][1];
        r_mesh.AddNode(new Node<DIM>(r_mesh.GetNumNodes(), location));
    }
    bool added = ghosts.size() > num_existing_ghosts;
    if (added)
    {
        p_population->rGetGhostNodes().resize(r_mesh.GetNumNodes(), true);
    }
    return added;
}

template<unsigned DIM>
void GhostNodeModifierMerged<DIM>::OutputSimulationModifierParameters(out_stream& rParamsFile)
{
    *rParamsFile << "\t\t\t<GhostDistanceFactor>" << mGhostDistanceFactor << "</GhostDistanceFactor>\n";
    *rParamsFile << "\t\t\t<FarCornerFactor>" << mFarCornerFactor << "</FarCornerFactor>\n";
    *rParamsFile << "\t\t\t<MinGhostSpacingFactor>" << mMinGhostSpacingFactor << "</MinGhostSpacingFactor>\n";
    *rParamsFile << "\t\t\t<DensityRadius>" << mDensityRadius << "</DensityRadius>\n";
    *rParamsFile << "\t\t\t<MaxNodesWithinDensityRadius>" << mMaxNodesWithinDensityRadius << "</MaxNodesWithinDensityRadius>\n";

    // Call method on direct parent class
    AbstractCellBasedSimulationModifier<DIM>::OutputSimulationModifierParameters(rParamsFile);
}

// Explicit instantiation
template class GhostNodeModifierMerged<1>;
template class GhostNodeModifierMerged<2>;
template class GhostNodeModifierMerged<3>;

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(GhostNodeModifierMerged)
