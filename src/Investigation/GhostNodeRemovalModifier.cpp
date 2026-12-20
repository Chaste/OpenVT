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

#include "GhostNodeRemovalModifier.hpp"
#include "MeshBasedCellPopulationWithGhostNodes.hpp"
#include "RandomNumberGenerator.hpp"

template<unsigned DIM>
GhostNodeRemovalModifier<DIM>::GhostNodeRemovalModifier()
    : AbstractCellBasedSimulationModifier<DIM>(),
    mVolumeThreshold(0.1)
{
}

template<unsigned DIM>
GhostNodeRemovalModifier<DIM>::~GhostNodeRemovalModifier()
{
}

template<unsigned DIM>
void GhostNodeRemovalModifier<DIM>::SetVolumeThreshold(double volumeThreshold)
{
	mVolumeThreshold = volumeThreshold;
}

template<unsigned DIM>
void GhostNodeRemovalModifier<DIM>::UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    UpdateGhostNodes(rCellPopulation);
}

template<unsigned DIM>
void GhostNodeRemovalModifier<DIM>::SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory)
{
}

template<unsigned DIM>
void GhostNodeRemovalModifier<DIM>::UpdateGhostNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    // Make sure the cell population is updated
    rCellPopulation.Update();

    assert((dynamic_cast<MeshBasedCellPopulationWithGhostNodes<DIM>*>(&rCellPopulation)));
    
    MeshBasedCellPopulationWithGhostNodes<DIM>* p_static_cast_cell_population = static_cast<MeshBasedCellPopulationWithGhostNodes<DIM>*>(&rCellPopulation);

    double dt = SimulationTime::Instance()->GetTimeStep();
    double reproduction_time = 1.0;
    double acceptance_probability = dt / reproduction_time;
    if (acceptance_probability < 0.0)
    {
        acceptance_probability = 0.0;
    }
    if (acceptance_probability > 1.0)
    {
        acceptance_probability = 1.0;
    }


    for (typename AbstractMesh<DIM, DIM>::NodeIterator node_iter = p_static_cast_cell_population->rGetMesh().GetNodeIteratorBegin();
         node_iter != p_static_cast_cell_population->rGetMesh().GetNodeIteratorEnd();
         ++node_iter)
    {
        unsigned node_index = node_iter->GetIndex();

        if (p_static_cast_cell_population->IsGhostNode(node_index))
        {
            std::set<unsigned> first_shell = p_static_cast_cell_population->GetNeighbouringNodeIndices(node_index);
            std::set<unsigned> visited_nodes;
            visited_nodes.insert(node_index);
            visited_nodes.insert(first_shell.begin(), first_shell.end());

            std::set<unsigned> second_shell;
            for (std::set<unsigned>::const_iterator iter = first_shell.begin(); iter != first_shell.end(); ++iter)
            {
                std::set<unsigned> neighbours = p_static_cast_cell_population->GetNeighbouringNodeIndices(*iter);
                for (std::set<unsigned>::const_iterator neighbour_iter = neighbours.begin(); neighbour_iter != neighbours.end(); ++neighbour_iter)
                {
                    if (visited_nodes.find(*neighbour_iter) == visited_nodes.end())
                    {
                        second_shell.insert(*neighbour_iter);
                    }
                }
            }
            visited_nodes.insert(second_shell.begin(), second_shell.end());

            std::set<unsigned> third_shell;
            for (std::set<unsigned>::const_iterator iter = second_shell.begin(); iter != second_shell.end(); ++iter)
            {
                std::set<unsigned> neighbours = p_static_cast_cell_population->GetNeighbouringNodeIndices(*iter);
                for (std::set<unsigned>::const_iterator neighbour_iter = neighbours.begin(); neighbour_iter != neighbours.end(); ++neighbour_iter)
                {
                    if (visited_nodes.find(*neighbour_iter) == visited_nodes.end())
                    {
                        third_shell.insert(*neighbour_iter);
                    }
                }
            }

            bool has_real_node_within_three_hops = false;
            const std::set<unsigned>* shells[] = {&first_shell, &second_shell, &third_shell};
            for (unsigned shell_index = 0; shell_index < 3; ++shell_index)
            {
                for (std::set<unsigned>::const_iterator iter = shells[shell_index]->begin();
                     iter != shells[shell_index]->end(); ++iter)
                {
                    if (!p_static_cast_cell_population->IsGhostNode(*iter))
                    {
                        has_real_node_within_three_hops = true;
                        break;
                    }
                }
                if (has_real_node_within_three_hops)
                {
                    break;
                }
            }

            bool is_close_to_boundary = false;
            for (std::set<unsigned>::const_iterator iter = second_shell.begin(); iter != second_shell.end(); ++iter)
            {
                if (p_static_cast_cell_population->IsGhostNode(*iter))
                {
                    std::set<unsigned> neighbours = p_static_cast_cell_population->GetNeighbouringNodeIndices(*iter);
                    unsigned ghost_neighbour_count = 0;
                    bool has_real_neighbour = false;
                    for (std::set<unsigned>::const_iterator neighbour_iter = neighbours.begin(); neighbour_iter != neighbours.end(); ++neighbour_iter)
                    {
                        if (p_static_cast_cell_population->IsGhostNode(*neighbour_iter))
                        {
                            ++ghost_neighbour_count;
                        }
                        else
                        {
                            has_real_neighbour = true;
                        }
                    }

                    if (ghost_neighbour_count < 5 && !has_real_neighbour)
                    {
                        is_close_to_boundary = true;
                        break;
                    }
                }
            }

            double random_value = RandomNumberGenerator::Instance()->ranf();
            if (!has_real_node_within_three_hops && is_close_to_boundary && random_value < acceptance_probability)
            {
                p_static_cast_cell_population->RemoveGhostNode(node_index);
            }
        }
    }

    // This calls ReMesh() and updates all the Cell locations. 
    p_static_cast_cell_population->Update();


}

template<unsigned DIM>
void GhostNodeRemovalModifier<DIM>::OutputSimulationModifierParameters(out_stream& rParamsFile)
{
    // No parameters to output, so just call method on direct parent class
    AbstractCellBasedSimulationModifier<DIM>::OutputSimulationModifierParameters(rParamsFile);
}

// Explicit instantiation
template class GhostNodeRemovalModifier<1>;
template class GhostNodeRemovalModifier<2>;
template class GhostNodeRemovalModifier<3>;

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(GhostNodeRemovalModifier)
