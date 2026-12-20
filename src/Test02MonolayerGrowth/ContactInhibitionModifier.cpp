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

#include <cmath>
#include <cfloat>
#include <algorithm>

#include "Debug.hpp"
#include "OffLatticeSimulation.hpp"

#include "ContactInhibitionModifier.hpp"
#include "FixedDurationCellCycleModel.hpp"
#include "VertexBasedCellPopulation.hpp"
#include "MeshBasedCellPopulationWithGhostNodes.hpp"




template<unsigned DIM>
ContactInhibitionModifier<DIM>::ContactInhibitionModifier()
    : AbstractCellBasedSimulationModifier<DIM>()
{
}

template<unsigned DIM>
ContactInhibitionModifier<DIM>::~ContactInhibitionModifier()
{
}

template<unsigned DIM>
void ContactInhibitionModifier<DIM>::UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    UpdateCellData(rCellPopulation);
}

template<unsigned DIM>
void ContactInhibitionModifier<DIM>::SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory)
{
    /*
     * We must update CellData in SetupSolve(), otherwise it will not have been
     * fully initialised by the time we enter the main time loop.
     */
    UpdateCellData(rCellPopulation);
}

template<unsigned DIM>
void ContactInhibitionModifier<DIM>::UpdateCellData(AbstractCellPopulation<DIM,DIM>& rCellPopulation)
{
    rCellPopulation.Update(); // Make sure the cell population is updated
    
    // check if the cell population is a vertex-based cell population
    if (dynamic_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation))
    // if (dynamic_cast<VertexBasedCellPopulation<DIM>*>(pCellPopulation) == nullptr)
    {
        bool use_normalised_scalling = true;

        VertexBasedCellPopulation<DIM>* p_cell_population = static_cast<VertexBasedCellPopulation<DIM>*>(&rCellPopulation);
        
        // get a reference to the mesh
        MutableVertexMesh<DIM,DIM>* p_mesh = static_cast<MutableVertexMesh<DIM,DIM>*>(&(p_cell_population->rGetMesh()));

        // unsigned num_nodes = p_cell_population->GetNumNodes();
        unsigned num_elements = p_cell_population->GetNumElements();


        std::vector<double> element_areas(num_elements);
        std::vector<double> element_perimeters(num_elements);

        double max_free_area_boundary = 0.0;
        double max_free_area_internal = 0.0;
        
        for (typename VertexMesh<DIM,DIM>::VertexElementIterator elem_iter = p_mesh->GetElementIteratorBegin();
            elem_iter != p_mesh->GetElementIteratorEnd();
            ++elem_iter)
        {
            // unsigned elem_index = elem_iter->GetIndex();
            // element_areas[elem_index] = p_mesh->GetVolumeOfElement(elem_index);
            // element_perimeters[elem_index] = p_mesh->GetSurfaceAreaOfElement(elem_index);

            // double pink_perimeter = 0.0;
            // double yellow_perimeter = 0.0;
            // // get all the nodes in the element
            // VertexElement<DIM, DIM>* p_element = p_cell_population->GetElement(elem_index);
            // std::set<unsigned> node_indices;
            // for (unsigned node_index = 0; node_index < p_element->GetNumNodes(); ++node_index)
            // {
            //     node_indices.insert(p_element->GetNode(node_index)->GetIndex());
            // }
            
            // for (std::set<unsigned>::iterator node_iter = node_indices.begin(); node_iter != node_indices.end(); ++node_iter)
            // {
            //     Node<DIM>* p_node = p_cell_population->GetNode(*node_iter);
            //     unsigned node_index = *node_iter;
            //     // Find the indices of the elements owned by this node
            //     std::set<unsigned> containing_elem_indices = p_cell_population->GetNode(node_index)->rGetContainingElementIndices();

            //     VertexElement<DIM, DIM>* p_element = p_cell_population->GetElement(elem_index);
            //     unsigned local_index = p_element->GetNodeLocalIndex(node_index);
            //     unsigned num_nodes_elem = p_element->GetNumNodes();

            //     int num_containing_elements = containing_elem_indices.size();
            //     if (num_containing_elements <= 2)
            //     {
            //         // node is a boundary node
            //         // find the other node in the element that is not the current node
            //         unsigned next_node_local_index = (local_index+1)%num_nodes_elem;
            //         Node<DIM>* p_next_node = p_element->GetNode(next_node_local_index);

            //         std::set<unsigned> next_node_containing_elem_indices = p_cell_population->GetNode(next_node_local_index)->rGetContainingElementIndices();
            //         // if (next_node_containing_elem_indices.size() <= 2)
            //         if (p_next_node->IsBoundaryNode())
            //         {
            //             // get the distance between the two nodes
            //             c_vector<double, DIM> node_location = p_node->rGetLocation();
            //             c_vector<double, DIM> next_node_location = p_next_node->rGetLocation();
            //             double distance = norm_2(node_location - next_node_location);

            //             pink_perimeter = pink_perimeter + distance;
            //             yellow_perimeter = yellow_perimeter + distance;
            //         }
            //         else
            //         {
            //             // get the distance between the two nodes
            //             c_vector<double, DIM> node_location = p_node->rGetLocation();
            //             c_vector<double, DIM> next_node_location = p_next_node->rGetLocation();
            //             double distance = norm_2(node_location - next_node_location);

            //             yellow_perimeter = yellow_perimeter + distance;
            //         }

            //     }
            // }
            // // get the cell associated with this element
            // CellPtr p_cell = p_cell_population->GetCellUsingLocationIndex(elem_index);

            // // double yellow_perimeter = element_perimeters[elem_index];
            // double free_surface_fraction = pink_perimeter / (yellow_perimeter);

            // free_surface_fraction = std::max(0.0, std::min(1.0, free_surface_fraction));

            unsigned elem_index = elem_iter->GetIndex();
            element_areas[elem_index] = p_mesh->GetVolumeOfElement(elem_index);
            element_perimeters[elem_index] = p_mesh->GetSurfaceAreaOfElement(elem_index);

            // calculate the number of neighbouring elements (cells) for each element (cell)

            unsigned is_boundary_element = 0;

            double pink_perimeter = 0.0;
            double yellow_perimeter = 0.0;
            VertexElement<DIM, DIM>* p_element = p_cell_population->GetElement(elem_index);
            for (unsigned local_index = 0; local_index < p_element->GetNumNodes(); ++local_index)
            {
                unsigned num_nodes_elem = p_element->GetNumNodes();
                unsigned next_node_local_index = (local_index + 1) % num_nodes_elem;
                Node<DIM>* p_node = p_element->GetNode(local_index);
                Node<DIM>* p_next_node = p_element->GetNode(next_node_local_index);

                is_boundary_element = is_boundary_element + p_node->IsBoundaryNode();

                double edge_length = norm_2(p_mesh->GetVectorFromAtoB(p_node->rGetLocation(), p_next_node->rGetLocation()));
                yellow_perimeter += edge_length;

                

                std::set<unsigned> shared_element_indices;
                std::set_intersection(p_node->rGetContainingElementIndices().begin(),
                                      p_node->rGetContainingElementIndices().end(),
                                      p_next_node->rGetContainingElementIndices().begin(),
                                      p_next_node->rGetContainingElementIndices().end(),
                                      std::inserter(shared_element_indices, shared_element_indices.begin()));
                if (shared_element_indices.size() == 1)
                {
                    pink_perimeter += edge_length;
                }
            }
            // get the cell associated with this element
            CellPtr p_cell = p_cell_population->GetCellUsingLocationIndex(elem_index);

            // double yellow_perimeter = element_perimeters[elem_index];
            double free_surface_fraction = pink_perimeter / (yellow_perimeter);

            free_surface_fraction = std::max(0.0, std::min(1.0, free_surface_fraction));
            p_cell->GetCellData()->SetItem("FreeSurfaceFraction", free_surface_fraction);

            unsigned num_neighbours = p_cell_population->GetNeighbouringLocationIndices(p_cell).size();
            // PRINT_VARIABLE(num_neighbours);
            p_cell->GetCellData()->SetItem("Num_Neighbours", num_neighbours);


            double target_area = p_cell->GetCellData()->GetItem("target area");
            double free_area_fraction = element_areas[elem_index] / (target_area);

            bool boundary_cell = bool (is_boundary_element > 0);
            p_cell->GetCellData()->SetItem("IsBoundaryCell", boundary_cell);

            double true_free_area_fraction = free_area_fraction;
            // PRINT_2_VARIABLES(num_neighbours,free_area_fraction);

            if (boundary_cell)
            {
                if (free_area_fraction > max_free_area_boundary)
                {
                    max_free_area_boundary = free_area_fraction;
                }

                // if (num_neighbours == 8)
                // {
                //     free_area_fraction = free_area_fraction / (1.0);
                // }
                // // else if (num_neighbours == 7)
                // // {
                // //     free_area_fraction = free_area_fraction / (1.0);
                // // }
                // else if (num_neighbours == 6)
                // {
                //     free_area_fraction = free_area_fraction / (0.866);
                // }
                // else if (num_neighbours == 5)
                // {
                //     free_area_fraction = free_area_fraction / (0.866);
                // }
                // else if (num_neighbours == 4)
                // {
                //     // free_area_fraction = free_area_fraction / (0.748);
                //     free_area_fraction = free_area_fraction / (0.866);
                // }
                // else if (num_neighbours == 3)
                // {
                //     // free_area_fraction = free_area_fraction / (0.730);
                //     free_area_fraction = free_area_fraction / (0.75);
                // }
                // else if (num_neighbours == 2)
                // {
                //     free_area_fraction = free_area_fraction / (0.698);
                // }
                // else if (num_neighbours == 1)
                // {
                //     free_area_fraction = free_area_fraction / (0.663);
                // }
                // else if (num_neighbours == 0)
                // {
                //     free_area_fraction = free_area_fraction / (0.59);
                // }
                // else
                // {
                //     free_area_fraction = free_area_fraction * (1.0);
                // }
            }
            else
            {
                // if (num_neighbours == 6)
                // {
                //     free_area_fraction = free_area_fraction/(0.789076);
                // }
                // else
                // {
                // free_area_fraction = free_area_fraction/(0.805);
                // free_area_fraction = free_area_fraction/(std::sqrt(3.0)/2.0);
                
                // PRINT_2_VARIABLES(num_neighbours,free_area_fraction);

                // if (free_area_fraction > 1.0)
                // {
                //     free_area_fraction = true_free_area_fraction;
                // }

                if (free_area_fraction > max_free_area_internal)
                {
                    max_free_area_internal = free_area_fraction;
                }
            }
            

            // if (free_area_fraction > 1.0)
            // {
            //     free_area_fraction = true_free_area_fraction;
            // }
            

            // free_area_fraction = free_area_fraction / (0.8);


            free_area_fraction = std::max(0.0, std::min(1.0, free_area_fraction));
            p_cell->GetCellData()->SetItem("FreeAreaFraction", free_area_fraction);

            p_cell->GetCellData()->SetItem("cell_area", element_areas[elem_index]);
            p_cell->GetCellData()->SetItem("cell_perimeter", element_perimeters[elem_index]);
            
            
        }

        for (typename VertexMesh<DIM,DIM>::VertexElementIterator elem_iter = p_mesh->GetElementIteratorBegin();
            elem_iter != p_mesh->GetElementIteratorEnd();
            ++elem_iter)
        {
            unsigned elem_index = elem_iter->GetIndex();
            CellPtr p_cell = p_cell_population->GetCellUsingLocationIndex(elem_index);
            double free_area_fraction = p_cell->GetCellData()->GetItem("FreeAreaFraction");
            unsigned num_neighbours = p_cell->GetCellData()->GetItem("Num_Neighbours");

            bool boundary_cell = p_cell->GetCellData()->GetItem("IsBoundaryCell");

            if (use_normalised_scalling)
            {
                if (boundary_cell)
                {
                    free_area_fraction = free_area_fraction/(0.99*max_free_area_boundary);
                }
                else
                {
                    free_area_fraction = free_area_fraction/(0.99*max_free_area_internal);
                }
            }
            else
            {
                if (boundary_cell)
                {
                    if (num_neighbours == 8)
                    {
                        free_area_fraction = free_area_fraction / (1.0);
                    }
                    // else if (num_neighbours == 7)
                    // {
                    //     free_area_fraction = free_area_fraction / (1.0);
                    // }
                    else if (num_neighbours == 6)
                    {
                        free_area_fraction = free_area_fraction / (0.866);
                    }
                    else if (num_neighbours == 5)
                    {
                        free_area_fraction = free_area_fraction / (0.866);
                    }
                    else if (num_neighbours == 4)
                    {
                        // free_area_fraction = free_area_fraction / (0.748);
                        free_area_fraction = free_area_fraction / (0.866);
                    }
                    else if (num_neighbours == 3)
                    {
                        // free_area_fraction = free_area_fraction / (0.730);
                        free_area_fraction = free_area_fraction / (0.75);
                    }
                    else if (num_neighbours == 2)
                    {
                        free_area_fraction = free_area_fraction / (0.698);
                    }
                    else if (num_neighbours == 1)
                    {
                        free_area_fraction = free_area_fraction / (0.663);
                    }
                    else if (num_neighbours == 0)
                    {
                        free_area_fraction = free_area_fraction / (0.59);
                    }
                    else
                    {
                        free_area_fraction = free_area_fraction * (1.0);
                    }
                }
                else
                {
                    // if (num_neighbours == 6)
                    // {
                    //     free_area_fraction = free_area_fraction/(0.789076);
                    // }
                    // else
                    // {
                    // free_area_fraction = free_area_fraction/(0.805);
                    free_area_fraction = free_area_fraction/(std::sqrt(3.0)/2.0);
                    
                    // PRINT_2_VARIABLES(num_neighbours,free_area_fraction);

                    // if (free_area_fraction > 1.0)
                    // {
                    //     free_area_fraction = true_free_area_fraction;
                    // }
                }
            }
            
            free_area_fraction = std::max(0.0, std::min(1.0, free_area_fraction));
            p_cell->GetCellData()->SetItem("FreeAreaFraction", free_area_fraction);


        }


    }
    else if (dynamic_cast<MeshBasedCellPopulationWithGhostNodes<DIM>*>(&rCellPopulation))
    {
        // Voronoi tessellation (VT) model: real cells plus ghost nodes on a Delaunay mesh.
        MeshBasedCellPopulationWithGhostNodes<DIM>* p_mesh_population =
            dynamic_cast<MeshBasedCellPopulationWithGhostNodes<DIM>*>(&rCellPopulation);
        MutableMesh<DIM,DIM>& rMesh = p_mesh_population->rGetMesh();

        // Circumcentre of the triangle ABC (2D)
        auto circumcentre = [](const c_vector<double,DIM>& A, const c_vector<double,DIM>& B,
                               const c_vector<double,DIM>& C, const c_vector<double,DIM>& fallback)
        {
            c_vector<double,DIM> centre = fallback;
            double d = 2.0*(A[0]*(B[1]-C[1]) + B[0]*(C[1]-A[1]) + C[0]*(A[1]-B[1]));
            if (DIM == 2 && std::fabs(d) > 1e-12)
            {
                centre[0] = ((inner_prod(A,A))*(B[1]-C[1]) + (inner_prod(B,B))*(C[1]-A[1]) + (inner_prod(C,C))*(A[1]-B[1])) / d;
                centre[1] = ((inner_prod(A,A))*(C[0]-B[0]) + (inner_prod(B,B))*(A[0]-C[0]) + (inner_prod(C,C))*(B[0]-A[0])) / d;
            }
            return centre;
        };

        // One Voronoi corner: the circumcentre of a Delaunay triangle around the cell, with its
        // angle about the cell centre (computed once, rather than inside every sort comparison).
        struct Corner
        {
            double angle;
            unsigned elem_index;
            c_vector<double,DIM> position;
        };
        auto by_angle = [](const Corner& a, const Corner& b) { return a.angle < b.angle; };

        std::vector<Corner> corners;        // actual Voronoi polygon
        std::vector<Corner> ideal_corners;  // idealised polygon (neighbour distances = sum of radii)

        for (typename AbstractCellPopulation<DIM>::Iterator pCell = rCellPopulation.Begin();
            pCell != rCellPopulation.End();
            ++pCell)
        {
            double cell_radius = pCell->GetCellData()->GetItem("Radius");

            unsigned node_index = p_mesh_population->GetLocationIndexUsingCell(*pCell);
            Node<DIM>* p_node = rMesh.GetNode(node_index);
            const std::set<unsigned>& r_element_indices = p_node->rGetContainingElementIndices();
            const c_vector<double,DIM> centre_loc = p_node->rGetLocation();

            corners.clear();
            ideal_corners.clear();

            for (unsigned elem_index : r_element_indices)
            {
                Element<DIM,DIM>* p_elem = rMesh.GetElement(elem_index);

                // Actual Voronoi corner
                c_vector<double,DIM> centre = circumcentre(p_elem->GetNode(0)->rGetLocation(),
                                                           p_elem->GetNode(1)->rGetLocation(),
                                                           p_elem->GetNode(2)->rGetLocation(),
                                                           centre_loc);
                corners.push_back(Corner{atan2(centre[1]-centre_loc[1], centre[0]-centre_loc[0]), elem_index, centre});

                // Idealised corner: keep neighbour directions, replace distances to real
                // neighbours by the sum of the two radii
                c_vector<double,DIM> ideal_vertices[3];
                for (unsigned n = 0; n < 3; ++n)
                {
                    unsigned global_index = p_elem->GetNodeGlobalIndex(n);
                    c_vector<double,DIM> node_loc = rMesh.GetNode(global_index)->rGetLocation();

                    if (global_index == node_index)
                    {
                        ideal_vertices[n] = centre_loc;
                        continue;
                    }

                    c_vector<double,DIM> direction = node_loc - centre_loc;
                    double distance = norm_2(direction);

                    double ideal_distance = distance;
                    if (distance > 1e-12 && !p_mesh_population->IsGhostNode(global_index))
                    {
                        CellPtr p_neighbour_cell = p_mesh_population->GetCellUsingLocationIndex(global_index);
                        double neighbour_radius = p_neighbour_cell->GetCellData()->GetItem("Radius");
                        ideal_distance = cell_radius + neighbour_radius;
                    }

                    if (distance > 1e-12)
                    {
                        ideal_vertices[n] = centre_loc + (ideal_distance/distance)*direction;
                    }
                    else
                    {
                        ideal_vertices[n] = node_loc;
                    }
                }
                c_vector<double,DIM> ideal_centre = circumcentre(ideal_vertices[0], ideal_vertices[1], ideal_vertices[2], centre_loc);
                ideal_corners.push_back(Corner{atan2(ideal_centre[1]-centre_loc[1], ideal_centre[0]-centre_loc[0]), elem_index, ideal_centre});
            }

            // Sort the corners around the cell centre
            std::sort(corners.begin(), corners.end(), by_angle);
            std::sort(ideal_corners.begin(), ideal_corners.end(), by_angle);

            // Polygon area (shoelace formula)
            auto polygon_area = [](const std::vector<Corner>& rCorners)
            {
                double signed_area_twice = 0.0;
                for (unsigned i=0; i<rCorners.size(); ++i)
                {
                    unsigned j = (i+1)%rCorners.size();
                    const c_vector<double,DIM>& p_i = rCorners[i].position;
                    const c_vector<double,DIM>& p_j = rCorners[j].position;
                    signed_area_twice += p_i[0]*p_j[1] - p_j[0]*p_i[1];
                }
                return 0.5*std::fabs(signed_area_twice);
            };

            // Idealised Voronoi area for this cell, using radius-based inter-cell distances.
            double idealised_volume = 0.0;
            if (DIM == 2 && ideal_corners.size() >= 3)
            {
                idealised_volume = polygon_area(ideal_corners);
            }

            // Actual Voronoi area, from the same polygon used for the perimeter below. This is the
            // value GetVolumeOfCell() returned, but it no longer depends on a Voronoi tessellation
            // being rebuilt elsewhere (previously only CellVolumesWriter kept that up to date).
            // A cell on the edge of the Delaunay mesh (no ghost cover) has an unbounded Voronoi
            // cell: GetVolumeOfCell() returned DBL_MAX for it, which is kept here.
            bool on_mesh_boundary = p_node->IsBoundaryNode();
            double cell_area = DBL_MAX;
            if (DIM == 2 && !on_mesh_boundary && corners.size() >= 3)
            {
                cell_area = polygon_area(corners);
            }

            // Compute total perimeter and perimeter shared with ghost neighbours
            double perimeter = 0.0;
            double ghost_shared_perimeter = 0.0;
            double cell_shared_perimeter = 0.0;

            for (unsigned i=0; i<corners.size(); ++i)
            {
                unsigned j = (i+1)%corners.size();

                double edge_length = norm_2(corners[j].position - corners[i].position);
                perimeter += edge_length;

                // Shared Voronoi edge corresponds to the non-central node shared by these two triangles
                Element<DIM,DIM>* p_elem_a = rMesh.GetElement(corners[i].elem_index);
                Element<DIM,DIM>* p_elem_b = rMesh.GetElement(corners[j].elem_index);

                unsigned neighbour_node_index = node_index;
                for (unsigned na=0; na<3 && neighbour_node_index == node_index; ++na)
                {
                    unsigned n_idx = p_elem_a->GetNodeGlobalIndex(na);
                    if (n_idx == node_index)
                    {
                        continue;
                    }
                    for (unsigned nb=0; nb<3; ++nb)
                    {
                        if (p_elem_b->GetNodeGlobalIndex(nb) == n_idx)
                        {
                            neighbour_node_index = n_idx;
                            break;
                        }
                    }
                }

                if (neighbour_node_index != node_index && p_mesh_population->IsGhostNode(neighbour_node_index))
                {
                    ghost_shared_perimeter += edge_length;
                }
                else
                {
                    cell_shared_perimeter += edge_length;
                }
            }

            double free_surface_fraction = 0.0;
            // free_surface_fraction = ghost_shared_perimeter / (ghost_shared_perimeter + perimeter);
            free_surface_fraction = ghost_shared_perimeter / (perimeter);
            if (on_mesh_boundary)
            {
                // Unbounded Voronoi cell: the corner loop above wrongly closes the polygon across
                // the open side, so treat the whole surface as free.
                free_surface_fraction = 1.0;
            }
            free_surface_fraction = std::max(0.0, std::min(1.0, free_surface_fraction));

            double free_area_fraction = 0.0;
            free_area_fraction = cell_area / idealised_volume;
            free_area_fraction = std::max(0.0, std::min(1.0, free_area_fraction));
            pCell->GetCellData()->SetItem("FreeSurfaceFraction", free_surface_fraction);
            pCell->GetCellData()->SetItem("FreeAreaFraction",    free_area_fraction);
            pCell->GetCellData()->SetItem("IdealisedVolume",     idealised_volume);
        }
    }
    else
    {
        for (typename AbstractCellPopulation<DIM>::Iterator pCell = rCellPopulation.Begin();
            pCell != rCellPopulation.End();
            ++pCell)
        {
            // Use neighbouring location indices so this works for both centre-based and vertex-based populations
            unsigned index = rCellPopulation.GetLocationIndexUsingCell(*pCell);
            std::set<unsigned> neighbour_indices = rCellPopulation.GetNeighbouringLocationIndices(*pCell);

            c_vector<double, DIM> cell_position = rCellPopulation.GetLocationOfCellCentre(*pCell);

            // double ageA = pCell->GetAge();
            
            // double cellVolume = rCellPopulation.GetVolumeOfCell(*pCell);
            double cell_radius = pCell->GetCellData()->GetItem("Radius");
            // double cell_radius = rCellPopulation.GetNode(index)->GetRadius();

            double relative_surface_sum = 0.0;
            double relative_area_sum = 0.0;

            // Iterate over these neighbours
            for (std::set<unsigned>::iterator neighbour_iter = neighbour_indices.begin();
                neighbour_iter != neighbour_indices.end();
                ++neighbour_iter)
            {
                // Get Cell location index
                unsigned neighbour_index = *neighbour_iter;
                if(neighbour_index != index) // Don't consider the cell itself as a neighbour
                {
                    CellPtr p_neighbour_cell = rCellPopulation.GetCellUsingLocationIndex(neighbour_index);

                    c_vector<double, DIM> neighbouring_cell_position = rCellPopulation.GetLocationOfCellCentre(p_neighbour_cell);
                    // double neighbour_cellVolume = rCellPopulation.GetVolumeOfCell(p_neighbour_cell);
                    // double neighbouring_cell_radius = std::cbrt((3.0 * neighbour_cellVolume) / (4.0 * M_PI));
                    double neighbouring_cell_radius = p_neighbour_cell->GetCellData()->GetItem("Radius");

                    // Compute distance between cell centers
                    double distance_ij = norm_2(cell_position - neighbouring_cell_position);

                    if (distance_ij < (cell_radius + neighbouring_cell_radius)) // Only consider neighbours that are close enough to be in contact
                    {
                        double relative_radius = (distance_ij*distance_ij - neighbouring_cell_radius*neighbouring_cell_radius + cell_radius*cell_radius) / (2.0*distance_ij*cell_radius);
                        relative_radius = std::max(0.0, std::min(1.0, relative_radius));

                        relative_area_sum += (std::acos(relative_radius) - relative_radius*std::sqrt(1.0 - relative_radius*relative_radius));
                        relative_surface_sum += std::sqrt(1.0 - relative_radius*relative_radius);
                    }
                }
            }

            double free_surface_fraction = 1.0 - (relative_surface_sum / M_PI);
            if (free_surface_fraction < 0.0)
            {
                free_surface_fraction = 0.0;
            }
            double free_area_fraction    = 1.0 - (relative_area_sum / M_PI);
            if (free_area_fraction < 0.0)
            {
                free_area_fraction = 0.0;
            }

            // PRINT_2_VARIABLES(free_surface_fraction, free_area_fraction)

            // pCell->GetCellData()->SetItem("FreeSurfaceFraction", std::max(0.0, free_surface_fraction));
            // pCell->GetCellData()->SetItem("FreeAreaFraction",    std::max(0.0, free_area_fraction));
            pCell->GetCellData()->SetItem("FreeSurfaceFraction", free_surface_fraction);
            pCell->GetCellData()->SetItem("FreeAreaFraction",    free_area_fraction);


            // auto pCellCycleModel = static_cast<FixedDurationCellCycleModel*>(pCell->GetCellCycleModel());
            // double phaseG1Duration = pCellCycleModel->GetG1Duration() * 60.0;

            // // Compute target relative volume %
            // double targetRelativeVolume {0.0};

            // // Get current cell age in minutes
            // double cellAge = pCell->GetCellData()->GetItem("cell age") * 60.0;
            // if (cellAge < 0){
            //     cellAge = 0;
            // }

            // if (cellAge < phaseG1Duration)
            // {
            //     targetRelativeVolume = 100.0;

            // } else {
            //     double age = cellAge - phaseG1Duration;
            //     targetRelativeVolume = 100.0 + 0.2850 * age - 0.0002 * age * age;
            // }

            // // Compute target radius
            // double initialRadius = 0.5; // todo: fix magic number from test setup
            // double initialVolume = (4.0 * M_PI * initialRadius * initialRadius * initialRadius) / 3.0;
            // double targetVolume = (targetRelativeVolume * initialVolume) / 100.0;
            // double targetRadius = std::cbrt((3.0 * targetVolume) / (4.0 * M_PI));

            // // Set target radius
            // pCell->GetCellData()->SetItem("Radius", targetRadius);
            // pCell->GetCellData()->SetItem("TargetVolume", targetVolume);

            // // double cellVolume = rCellPopulation.GetVolumeOfCell(*pCell);
            // cell_radius = std::cbrt((3.0 * cellVolume) / (4.0 * M_PI));
            // pCell->GetCellData()->SetItem("Current Radius", cell_radius);
        }
    }

    // No second Update() here: only cell data was changed above, so the mesh is the same as after the
    // Update() at the start of this method, and a second full ReMesh would redo the T1/T3 checks for nothing.
}

template<unsigned DIM>
void ContactInhibitionModifier<DIM>::OutputSimulationModifierParameters(out_stream& rParamsFile)
{
    // No parameters to output, so just call method on direct parent class
    AbstractCellBasedSimulationModifier<DIM>::OutputSimulationModifierParameters(rParamsFile);
}

// Explicit instantiation
template class ContactInhibitionModifier<2>;
template class ContactInhibitionModifier<3>;

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(ContactInhibitionModifier)
