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

#include "GhostNodeAdderModifier.hpp"
#include "MeshBasedCellPopulationWithGhostNodes.hpp"
#include "RandomNumberGenerator.hpp"

#include <vector>
#include <map>
#include <set>
#include <algorithm>

template<unsigned DIM>
GhostNodeAdderModifier<DIM>::GhostNodeAdderModifier()
    : AbstractCellBasedSimulationModifier<DIM>(),
    mVolumeThreshold(0.0)
{
}

template<unsigned DIM>
GhostNodeAdderModifier<DIM>::~GhostNodeAdderModifier()
{
}

template<unsigned DIM>
void GhostNodeAdderModifier<DIM>::SetVolumeThreshold(double volumeThreshold)
{
	mVolumeThreshold = volumeThreshold;
}

template<unsigned DIM>
void GhostNodeAdderModifier<DIM>::UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    UpdateGhostNodes(rCellPopulation);
}

template<unsigned DIM>
void GhostNodeAdderModifier<DIM>::SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory)
{
}

template<unsigned DIM>
void GhostNodeAdderModifier<DIM>::UpdateGhostNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    
    // Make sure the cell population is updated
    rCellPopulation.Update();

    assert((dynamic_cast<MeshBasedCellPopulationWithGhostNodes<DIM>*>(&rCellPopulation)));
    
    MeshBasedCellPopulationWithGhostNodes<DIM>* p_static_cast_cell_population = static_cast<MeshBasedCellPopulationWithGhostNodes<DIM>*>(&rCellPopulation);

    // No Voronoi tessellation is needed here: the neighbour queries below use the Delaunay mesh,
    // which Update() has just rebuilt. (A CreateVoronoiTessellation() call here was unused work.)

    // Centre of the colony (mean position of the real cells). New ghost nodes are placed
    // outwards from here, so the placement does not depend on where the colony sits relative
    // to the origin.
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

    // Neighbour sets are looked up many times per call (a ghost's neighbours' neighbours, and
    // their neighbours), so cache them for the duration of this call.
    std::map<unsigned, std::set<unsigned> > neighbour_cache;
    auto get_neighbours = [&](unsigned index) -> const std::set<unsigned>&
    {
        typename std::map<unsigned, std::set<unsigned> >::iterator it = neighbour_cache.find(index);
        if (it == neighbour_cache.end())
        {
            it = neighbour_cache.insert(std::make_pair(index, p_static_cast_cell_population->GetNeighbouringNodeIndices(index))).first;
        }
        return it->second;
    };

    // deterimine the acceptance probability and displacement magnitude for adding ghost nodes
    // To do so, calculate the width of the actual tissue first
    // double tissue_width = 0.0;
    // typename AbstractMesh<DIM, DIM>::NodeIterator first_node_iter = rCellPopulation.rGetMesh().GetNodeIteratorBegin();
    // double max_x = first_node_iter->rGetLocation()[0];
    // double min_x = max_x;
    // double max_y = first_node_iter->rGetLocation()[1];
    // double min_y = max_y;
    // for (typename AbstractMesh<DIM, DIM>::NodeIterator node_iter = rCellPopulation.rGetMesh().GetNodeIteratorBegin();
    //      node_iter != rCellPopulation.rGetMesh().GetNodeIteratorEnd();
    //      ++node_iter)
    // {
    //     if (!p_static_cast_cell_population->IsGhostNode(node_iter->GetIndex()))
    //     {
    //         double node_x = node_iter->rGetLocation()[0];
    //         double node_y = node_iter->rGetLocation()[1];
    //         if (node_x > max_x)
    //         {
    //             max_x = node_x;
    //         }
    //         if (node_x < min_x)
    //         {
    //             min_x = node_x;
    //         }
    //         if (node_y > max_y)
    //         {
    //             max_y = node_y;
    //         }
    //         if (node_y < min_y)
    //         {
    //             min_y = node_y;
    //         }
    //     }        
    // }
    // tissue_width = std::max(max_x - min_x, max_y - min_y);

    // // determine the number of ghost nodes in the tissue and the number of real nodes in the tissue
    // unsigned num_ghost_nodes = p_static_cast_cell_population->GetGhostNodeIndices().size();
    // unsigned num_real_nodes = p_static_cast_cell_population->GetNumRealCells();

    // // the number of ghost nodes is determined by assuming a uniform density of real nodes over the
    // // tissue's bounding box, then requiring that an annulus of width 1/10th of the tissue width around
    // // the tissue be populated with ghost nodes at 1/10th of that density.
    // double real_node_density = (double)num_real_nodes / (tissue_width * tissue_width);
    // double annulus_width = 0.1 * tissue_width;
    // double desired_ghost_node_area = (tissue_width + 2.0*annulus_width) * (tissue_width + 2.0*annulus_width) - tissue_width * tissue_width;
    // double desired_num_ghost_nodes = 0.1 * real_node_density * desired_ghost_node_area;

    // double acceptance_probability = 0.0;
    // if (desired_num_ghost_nodes > 0.0 && num_ghost_nodes > 0)
    // {
    //     acceptance_probability = 0.05 * desired_num_ghost_nodes / (double)num_ghost_nodes;
    // }


    // Length scale for placing a new ghost node next to an existing one: the new node goes
    // 0.5-1.0 of this distance further out from the colony centre, with up to +/-0.5 of it
    // sideways (2D) so it never sits on top of the existing ghost. 1.0 is the ghost spring rest
    // length. (Previously the offset was +/-10% of the node's position vector, which grows with
    // colony size and placed half of all new ghosts INSIDE the tissue, up to ~7 cell widths deep
    // at 10,000 cells.)
    double ghost_offset_length = 1.0;

    
    // determine the number of ghost nodes in the tissue and the number of real nodes in the tissue
    unsigned num_ghost_nodes = p_static_cast_cell_population->GetGhostNodeIndices().size();
    unsigned num_real_nodes = p_static_cast_cell_population->GetNumRealCells();
    double acceptance_probability = 0.0;

    // acceptance_probability = 0.5 * ((double) num_real_nodes - (double) 1.0*num_ghost_nodes);
    double dt = SimulationTime::Instance()->GetTimeStep();
    double reproduction_time = 0.1;
    acceptance_probability = dt / reproduction_time;
    if (acceptance_probability < 0.0)
    {
        acceptance_probability = 0.0;
    }
    if (acceptance_probability > 1.0)
    {
        acceptance_probability = 1.0;
    }




    if(acceptance_probability > 0.0)
    {
        // Collect candidate locations first; adding nodes to the mesh mid-iteration would
        // invalidate the NodeIterator (it wraps the mesh's node vector, which can reallocate).
        std::vector<c_vector<double, DIM> > new_node_locations;

        for (typename AbstractMesh<DIM, DIM>::NodeIterator node_iter = p_static_cast_cell_population->rGetMesh().GetNodeIteratorBegin();
            node_iter != p_static_cast_cell_population->rGetMesh().GetNodeIteratorEnd();
            ++node_iter)
        {
            unsigned node_index = node_iter->GetIndex();

            if (p_static_cast_cell_population->IsGhostNode(node_index))
            {
                unsigned numb_real_neighbours = 0;
                const std::set<unsigned>& neighbour_indices = get_neighbours(node_index);
                bool has_second_order_real_neighbour = false;
                bool is_close_to_boundary = false;
                unsigned number_ghost_neighbours = 0;
                for (std::set<unsigned>::iterator iter = neighbour_indices.begin();
                iter != neighbour_indices.end(); ++iter)
                {
                    if (!p_static_cast_cell_population->IsGhostNode(*iter))
                    {
                        // neighbour_indices.erase(iter++);
                        numb_real_neighbours++;
                    }
                    else
                    {
                        const std::set<unsigned>& second_neighbour_indices = get_neighbours(*iter);
                        // remove the set neighbour_indices from the second_neighbour_indices to avoid double counting
                        for (std::set<unsigned>::iterator second_neighbour_iter = second_neighbour_indices.begin();
                            second_neighbour_iter != second_neighbour_indices.end(); ++second_neighbour_iter)
                        {
                            bool is_in_first_order_neighbours = neighbour_indices.find(*second_neighbour_iter) != neighbour_indices.end();
                            if (is_in_first_order_neighbours)
                            {
                                continue;
                            }
                            else
                            {
                                // check if the second order neighbour is a real node
                                if (!p_static_cast_cell_population->IsGhostNode(*second_neighbour_iter))
                                {
                                    has_second_order_real_neighbour = true;
                                }
                                else
                                {
                                    // check if the second order neighbour is close to the boundary.
                                    // This must use the second-order neighbour's OWN neighbour count;
                                    // previously it used second_neighbour_indices.size(), which is the
                                    // first-order ghost's count and the same for every pass of this loop.
                                    unsigned second_neighbour_size = get_neighbours(*second_neighbour_iter).size();
                                    if( second_neighbour_size < 5)
                                    {
                                        is_close_to_boundary = true;
                                    }
                                }
                                
                                if (has_second_order_real_neighbour && is_close_to_boundary)
                                {
                                    break;
                                }
                            }
                            
                        }
                        number_ghost_neighbours++;
                    }

                }
                if( (has_second_order_real_neighbour) && (is_close_to_boundary) )
                {
                    double scalled_acceptance_probability = 0.0;
                    // if( number_ghost_neighbours > 2)
                    // {
                    //     scalled_acceptance_probability = acceptance_probability/(double)number_ghost_neighbours;
                    // }
                    // if (numb_real_neighbours == 1)
                    // {
                    //     scalled_acceptance_probability = 1.0/((double)number_ghost_neighbours);
                    // }
                    scalled_acceptance_probability = acceptance_probability/((double)number_ghost_neighbours);
                    scalled_acceptance_probability = std::max(0.0, std::min(scalled_acceptance_probability, 1.0) );

                    // we are going to randomly add a ghost node with some acceptance probability, with some uniformly distributed probability.
                    double random_value = RandomNumberGenerator::Instance()->ranf(); // generates a random number between 0 and 1
                    if ( random_value < scalled_acceptance_probability )
                    {
                        // Unit vector pointing out of the colony at this ghost node
                        c_vector<double, DIM> outward = node_iter->rGetLocation() - colony_centroid;
                        double outward_norm = norm_2(outward);
                        if (outward_norm > 1e-12)
                        {
                            outward /= outward_norm;

                            double outward_step = (0.5 + 0.5*RandomNumberGenerator::Instance()->ranf()) * ghost_offset_length;
                            c_vector<double, DIM> new_node_location = node_iter->rGetLocation() + outward_step * outward;

                            if (DIM == 2)
                            {
                                c_vector<double, DIM> tangent;
                                tangent[0] = -outward[1];
                                tangent[1] = outward[0];
                                double sideways_step = (RandomNumberGenerator::Instance()->ranf() - 0.5) * ghost_offset_length;
                                new_node_location += sideways_step * tangent;
                            }
                            new_node_locations.push_back(new_node_location);
                        }
                    }
                }
            }
        }

        // Now it is safe to add the new nodes to the mesh.
        for (unsigned i=0; i<new_node_locations.size(); i++)
        {
            unsigned new_node_index = p_static_cast_cell_population->rGetMesh().GetNumNodes();
            Node<DIM>* p_new_ghost_node = new Node<DIM>(new_node_index, new_node_locations[i]);
            p_static_cast_cell_population->rGetMesh().AddNode(p_new_ghost_node);
        }

        // Grow mIsGhostNode to cover the new nodes and mark them as ghosts; without this the
        // subsequent ReMesh()/UpdateGhostNodesAfterReMesh() would index past the old vector's end.
        std::vector<bool>& r_is_ghost_node = p_static_cast_cell_population->rGetGhostNodes();
        r_is_ghost_node.resize(p_static_cast_cell_population->rGetMesh().GetNumNodes(), true);

        // This calls ReMesh() and updates all the Cell locations. 
        p_static_cast_cell_population->Update();
    }

}

template<unsigned DIM>
void GhostNodeAdderModifier<DIM>::OutputSimulationModifierParameters(out_stream& rParamsFile)
{
    // No parameters to output, so just call method on direct parent class
    AbstractCellBasedSimulationModifier<DIM>::OutputSimulationModifierParameters(rParamsFile);
}

// Explicit instantiation
template class GhostNodeAdderModifier<1>;
template class GhostNodeAdderModifier<2>;
template class GhostNodeAdderModifier<3>;

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(GhostNodeAdderModifier)
