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

#include "GhostNodePositionModifier.hpp"
#include "MeshBasedCellPopulationWithGhostNodes.hpp"
#include "SimulationTime.hpp"

template<unsigned DIM>
GhostNodePositionModifier<DIM>::GhostNodePositionModifier()
    : AbstractCellBasedSimulationModifier<DIM>(),
    mVolumeThreshold(0.0)
{
}

template<unsigned DIM>
GhostNodePositionModifier<DIM>::~GhostNodePositionModifier()
{
}

template<unsigned DIM>
void GhostNodePositionModifier<DIM>::SetVolumeThreshold(double volumeThreshold)
{
	mVolumeThreshold = volumeThreshold;
}

template<unsigned DIM>
void GhostNodePositionModifier<DIM>::UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    UpdateGhostNodes(rCellPopulation);
}

template<unsigned DIM>
void GhostNodePositionModifier<DIM>::SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory)
{
}

template<unsigned DIM>
void GhostNodePositionModifier<DIM>::UpdateGhostNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    // Make sure the cell population is updated
    rCellPopulation.Update();

    // Isolated ghost nodes are pushed outwards at this speed. It used to be a fixed 0.5 per
    // timestep, which made the push depend on dt; 100 = 0.5 / 0.005 keeps exactly the same
    // displacement at the current dt = 0.005.
    double ghost_push_speed = 100.0;
    double displacement_magnitude = ghost_push_speed * SimulationTime::Instance()->GetTimeStep();


    assert((dynamic_cast<MeshBasedCellPopulationWithGhostNodes<DIM>*>(&rCellPopulation)));

    MeshBasedCellPopulationWithGhostNodes<DIM>* p_static_cast_cell_population = static_cast<MeshBasedCellPopulationWithGhostNodes<DIM>*>(&rCellPopulation);

    // No Voronoi tessellation is needed here: GetNeighbouringNodeIndices() uses the Delaunay mesh,
    // which Update() has just rebuilt. (A CreateVoronoiTessellation() call here was unused work.)

    // Centre of the colony (mean position of the real cells); "outwards" is measured from here
    // rather than from the origin, so it stays correct if the colony drifts.
    c_vector<double, DIM> colony_centroid = zero_vector<double>(DIM);
    unsigned num_cells_in_centroid = 0;
    for (typename AbstractCellPopulation<DIM>::Iterator cell_iter = rCellPopulation.Begin();
         cell_iter != rCellPopulation.End();
         ++cell_iter)
    {
        colony_centroid += rCellPopulation.GetLocationOfCellCentre(*cell_iter);
        num_cells_in_centroid++;
    }
    if (num_cells_in_centroid > 0)
    {
        colony_centroid /= (double)num_cells_in_centroid;
    }

    for (typename AbstractMesh<DIM, DIM>::NodeIterator node_iter = p_static_cast_cell_population->rGetMesh().GetNodeIteratorBegin();
         node_iter != p_static_cast_cell_population->rGetMesh().GetNodeIteratorEnd();
         ++node_iter)
    {
        unsigned node_index = node_iter->GetIndex();

        if (p_static_cast_cell_population->IsGhostNode(node_index))
        {

            // If no ghost neighbours remove the ghost node
            std::set<unsigned> neighbour_indices = p_static_cast_cell_population->GetNeighbouringNodeIndices(node_index);

            for (std::set<unsigned>::iterator iter = neighbour_indices.begin();
                iter != neighbour_indices.end();)
            {
                if (!p_static_cast_cell_population->IsGhostNode(*iter))
                {
                    neighbour_indices.erase(iter++);
                }
                else
                {
                    ++iter;
                }
            }
            if (neighbour_indices.size() < 3)
            {
                // p_static_cast_cell_population->RemoveGhostNode(node_index);
                // get the position of the ghost node
                c_vector<double, DIM> ghost_node_position = p_static_cast_cell_population->rGetMesh().GetNode(node_index)->rGetLocation();
                
                // displace the ghost node radially away from the colony centre
                c_vector<double, DIM> outward = ghost_node_position - colony_centroid;
                double outward_norm = norm_2(outward);
                if (outward_norm > 1e-12) // guards the division (previously a ghost at the origin gave NaN)
                {
                    c_vector<double, DIM> displacement = displacement_magnitude * outward / outward_norm;
                    c_vector<double, DIM> new_ghost_node_position = ghost_node_position + displacement;

                    p_static_cast_cell_population->rGetMesh().GetNode(node_index)->rGetModifiableLocation() = new_ghost_node_position;
                }

            }
            
        }
    }

    // This calls ReMesh() and updates all the Cell locations. 
    p_static_cast_cell_population->Update();


}

template<unsigned DIM>
void GhostNodePositionModifier<DIM>::OutputSimulationModifierParameters(out_stream& rParamsFile)
{
    // No parameters to output, so just call method on direct parent class
    AbstractCellBasedSimulationModifier<DIM>::OutputSimulationModifierParameters(rParamsFile);
}

// Explicit instantiation
template class GhostNodePositionModifier<1>;
template class GhostNodePositionModifier<2>;
template class GhostNodePositionModifier<3>;

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(GhostNodePositionModifier)
