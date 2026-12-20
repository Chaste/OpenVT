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

#ifndef TEST02AMONOLAYERGROWTH_HPP_
#define TEST02AMONOLAYERGROWTH_HPP_

#include <cxxtest/TestSuite.h>

#include <cmath>
#include <algorithm>

// Must be included before other cell_based headers
#include "CellBasedSimulationArchiver.hpp"

#include "SmartPointers.hpp"
#include "AbstractCellBasedWithTimingsTestSuite.hpp"

#include "DefaultCellProliferativeType.hpp"

#include "CellIdWriter.hpp"
#include "CellAgesWriter.hpp"
#include "VoronoiDataWriter.hpp"
#include "CellMutationStatesWriter.hpp"
#include "NodeLocationWriter.hpp"

#include "ParabolicGrowingDomainPdeModifier.hpp"
#include "VolumeTrackingModifier.hpp"

#include "CellDataItemWriter.hpp"
#include "CellVolumesWriter.hpp"
#include "TissueWidthWriter.hpp"
#include "OffLatticeSimulation.hpp"
#include "OnLatticeSimulation.hpp"
#include "CellsGenerator.hpp"
#include "RandomCellKiller.hpp"

#include "MeshBasedCellPopulationWithGhostNodes.hpp"
#include "HoneycombMeshGenerator.hpp"
#include "GeneralisedLinearSpringForceWithMinDistanceItem.hpp"
#include "GeneralisedLinearSpringForce.hpp"

#include "NodeBasedCellPopulation.hpp"
#include "RepulsionForce.hpp"

#include "VertexBasedCellPopulation.hpp"
#include "HoneycombVertexMeshGenerator.hpp"
#include "NagaiHondaForce.hpp"
#include "SimpleTargetAreaModifier.hpp"

#include "FixedDurationCellCycleModelWithGrowthInhibition.hpp"
#include "FixedDurationCellCycleModelWithContactInhibition.hpp"
#include "FixedGrowthModelWithContactInhibition.hpp"
#include "ContactInhibitionModifier.hpp"
#include "GrowthInhibitionModifier.hpp"

#include "PottsBasedCellPopulation.hpp"
#include "PottsMeshGenerator.hpp"
#include "VolumeConstraintPottsUpdateRule.hpp"
#include "AdhesionPottsUpdateRule.hpp"
#include "SurfaceAreaConstraintPottsUpdateRule.hpp"

#include "CaBasedCellPopulation.hpp"
#include "DiffusionCaUpdateRule.hpp"

#include "RandomNumberGenerator.hpp"
#include "OffLatticeSimulationWithPopulationBasedStoppingEvent.hpp"

#include "PetscSetupAndFinalize.hpp"
// #include "CellContactInhibitionWriter.hpp"

#include "GhostNodeRemovalModifier.hpp"
#include "GhostNodePositionModifier.hpp"   // replaced by GhostNodeModifierMerged
#include "GhostNodeAdderModifier.hpp"
#include "GhostNodeModifierMerged.hpp"


class Test02aMonlayerGrowth : public AbstractCellBasedWithTimingsTestSuite
{
private:

    /* 
     * This is a helper method to generate cells and is used in all simulations.
     */ 
    void GenerateCells(unsigned num_cells, std::vector<CellPtr>& rCells, bool randomiseBirthTime, double p_beta, double p_gamma)
    {
        // MAKE_PTR(WildTypeCellMutationState, p_state);
        // MAKE_PTR(TransitCellProliferativeType, p_transit_type);
        // MAKE_PTR(StemCellProliferativeType, p_stem_type);

        // for (unsigned i=0; i<num_cells; i++)
        // {
        //     // FixedDurationCellCycleModelWithGrowthInhibition* p_cycle_model = new FixedDurationCellCycleModelWithGrowthInhibition();
        //     FixedGrowthModelWithContactInhibition* p_cycle_model = new FixedGrowthModelWithContactInhibition();
        //     p_cycle_model->SetDimension(2);

        //     CellPtr p_cell(new Cell(p_state, p_cycle_model));
        //     p_cell->SetCellProliferativeType(p_stem_type);
      

        //     double birth_time = -9.5;
        //     if (randomiseBirthTime) {
        //         // birth_time = -RandomNumberGenerator::Instance()->ranf() * 18.0;
        //         birth_time = -RandomNumberGenerator::Instance()->ranf() * 10.0;
        //     }
        //     p_cell->SetBirthTime(birth_time);
        //     // p_cycle_model->SetPhaseTimer(birth_time);
        //     // p_cycle_model->SetFreeAreaFraction(p_beta);
        //     // p_cycle_model->SetFreeSurfaceFraction(p_gamma);

        //     p_cell->InitialiseCellCycleModel();

        //     // Set Target Area so dont need to use a growth model in vertex simulations
        //     p_cell->GetCellData()->SetItem("final area", 2.0);
        //     p_cell->GetCellData()->SetItem("target area", 0.25*M_PI); //0.9116
        //     // p_cell->GetCellData()->SetItem("growth rate", 0.2); //0.1
        //     p_cell->GetCellData()->SetItem("growth rate", 0.9116*0.2); //0.9116

        //     p_cell->GetCellData()->SetItem("birth age", 10.0);

        //     p_cell->GetCellData()->SetItem("growth inhibited", 0.0);
        //     p_cell->GetCellData()->SetItem("Radius", 0.5);
        //     // p_cell->GetCellData()->SetItem("Initial_Radius", 0.35);
        //     p_cell->GetCellData()->SetItem("cell age", birth_time);
        //     p_cell->GetCellData()->SetItem("FreeSurfaceFraction", 1.0);
        //     p_cell->GetCellData()->SetItem("FreeAreaFraction", 1.0);
        //     p_cell->GetCellData()->SetItem("p_beta", p_beta);
        //     p_cell->GetCellData()->SetItem("p_gamma", p_gamma);
        //     rCells.push_back(p_cell);
        // }

        MAKE_PTR(WildTypeCellMutationState, p_state);
        MAKE_PTR(TransitCellProliferativeType, p_transit_type);
        MAKE_PTR(StemCellProliferativeType, p_stem_type);

        for (unsigned i=0; i<num_cells; i++)
        {
            //UniformlyDistributedCellCycleModel* p_cycle_model = new UniformlyDistributedCellCycleModel();
            // FixedDurationCellCycleModelWithGrowthInhibition* p_cycle_model = new FixedDurationCellCycleModelWithGrowthInhibition();
            FixedGrowthModelWithContactInhibition* p_cycle_model = new FixedGrowthModelWithContactInhibition();
            p_cycle_model->SetDimension(2);

            CellPtr p_cell(new Cell(p_state, p_cycle_model));
            p_cell->SetCellProliferativeType(p_stem_type);
      
            double growth_rate = 1.0/5.0;
            double initial_area = 1.0;
            double initial_radius = std::sqrt(initial_area / M_PI);
            double initial_final_area = RandomNumberGenerator::Instance()->NormalRandomDeviate(2.0, 0.2);
            double initial_birth_age = (initial_final_area - initial_area) / growth_rate;

            p_cell->SetBirthTime(SimulationTime::Instance()->GetTime());

            p_cell->InitialiseCellCycleModel();
            p_cell->GetCellData()->SetItem("IsVertexBased", 0.0);

            p_cell->GetCellData()->SetItem("final area", initial_final_area);
            p_cell->GetCellData()->SetItem("growth rate", growth_rate);
            p_cell->GetCellData()->SetItem("birth age", initial_birth_age);

            p_cell->GetCellData()->SetItem("growth inhibited", 0.0);
            p_cell->GetCellData()->SetItem("Radius", initial_radius);
            p_cell->GetCellData()->SetItem("Deformable Radius", initial_radius);
            p_cell->GetCellData()->SetItem("Initial_Area", initial_area);
            p_cell->GetCellData()->SetItem("target area", initial_area);
            p_cell->GetCellData()->SetItem("cell age", 0.0);
            p_cell->GetCellData()->SetItem("FreeSurfaceFraction", 1.0);
            p_cell->GetCellData()->SetItem("FreeAreaFraction", 1.0);
            p_cell->GetCellData()->SetItem("p_beta", p_beta);
            p_cell->GetCellData()->SetItem("p_gamma", p_gamma);
            rCells.push_back(p_cell);
          }
     }

public:

    /*
     * Simulate growth of a tissue monolayer without diffusion. Starts with a single cell
     */
    void Test2DMonolayerWithoutDiffusionSingleCell()
    {
        // reset the random number generator. The seed is optional (default 0); previously a
        // missing -random_seed fell back to 0 but still marked the test as failed (TS_ASSERT).
        double random_seed = 0.0;
        if (CommandLineArguments::Instance()->OptionExists("-random_seed"))
        {
          random_seed = CommandLineArguments::Instance()->GetDoubleCorrespondingToOption("-random_seed");
        }
        RandomNumberGenerator::Instance()->Reseed(random_seed);

        TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-p_beta"));
        double p_beta = CommandLineArguments::Instance()->GetDoubleCorrespondingToOption("-p_beta");

        TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-p_gamma"));
        double p_gamma = CommandLineArguments::Instance()->GetDoubleCorrespondingToOption("-p_gamma");

        TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-end_time"));
        double end_time = CommandLineArguments::Instance()->GetDoubleCorrespondingToOption("-end_time");

        // Number of timesteps between outputs. Read as a double (the runner passes e.g. 250.0) and
        // ROUNDED to the nearest whole number; it used to be truncated when passed to the unsigned
        // setter, so e.g. 249.9999 became 249.
        TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-sample_rate"));
        double sample_rate_input = CommandLineArguments::Instance()->GetDoubleCorrespondingToOption("-sample_rate");
        unsigned sample_rate = (unsigned) std::max(1L, std::lround(sample_rate_input));

        TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-output_name"));
        std::string output_name = CommandLineArguments::Instance()->GetStringCorrespondingToOption("-output_name");

        TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-cut_off_length"));
        double cut_off_length = CommandLineArguments::Instance()->GetDoubleCorrespondingToOption("-cut_off_length");


        // static const double end_time = 200; //28*24; // 28 days first 14 days and second 14 days can be separated 

        HoneycombMeshGenerator generator(1, 1, 3, 1);
        boost::shared_ptr<MutableMesh<2,2> > p_mesh = generator.GetMesh();

        // Get location indices corresponding to real cells
        std::vector<unsigned> location_indices = generator.GetCellLocationIndices();

        // Create cell population
        std::vector<CellPtr> cells;
        // GenerateCells(p_mesh->GetNumNodes(),cells, false, p_beta, p_gamma);
        GenerateCells(1, cells, false, p_beta, p_gamma);
         
        // Ghost nodes are placed by GhostNodeModifierMerged (at 2 x cell radius from the real cells),
        // so their springs are switched off; otherwise the springs (rest length 1.0) would pull them
        // back in between steps. Ghosts never push real cells either way.
        double ghost_cell_stifness = 0.0;   // was 100.0
        double ghost_ghost_stifness = 0.0;  // was 50.0
        MeshBasedCellPopulationWithGhostNodes<2> cell_population(*p_mesh, cells, location_indices, false, ghost_cell_stifness, ghost_ghost_stifness);

        
        // std::vector<double> cell_1 = {0.0, 0.0};
        // Node<2> node1(0, cell_1.data(), false);
        // p_mesh->AddNode(&node1);

        // p_mesh->SetMaximumInteractionDistance(1.1*cut_off_length);
  
        double division_separation = 2.0*(std::sqrt(1.0/M_PI));

        // MeshBasedCellPopulationWithGhostNodes<2> cell_population(*p_mesh, cells);

        
       

        cell_population.AddCellWriter<CellIdWriter>();
        // cell_population.AddCellWriter<CellAgesWriter>();
        // cell_population.AddCellWriter<CellMutationStatesWriter>();
        // CellVolumesWriter removed: only the radius data are used, and with this writer attached every
        // Update() rebuilt the full Voronoi tessellation just to write cellareas.dat.
        // cell_population.AddCellWriter<CellVolumesWriter>();
        // cell_population.AddCellWriter<CellContactInhibitionWriter>();
        // cell_population.AddPopulationWriter<TissueWidthWriter>();
        cell_population.SetMeinekeDivisionSeparation(division_separation);
        // cell_population.SetUseVariableRadii(true);
        cell_population.SetWriteVtkAsPoints(true); 

        OffLatticeSimulationWithPopulationBasedStoppingEvent simulator(cell_population); 
        simulator.SetOutputDirectory(output_name);
        simulator.SetDt(0.005);
        simulator.SetSamplingTimestepMultiple(sample_rate); // Every 4 hours
        simulator.SetEndTime(end_time);
        // simulator.SetOutputDivisionLocations(true);

 

        // Create a force law and pass it to the simulation
        MAKE_PTR(GeneralisedLinearSpringForceWithMinDistanceItem<2>, p_linear_force);
        // p_linear_force->SetMeinekeSpringStiffness(30); //2.7 //15
        p_linear_force->SetMeinekeSpringStiffness(18.2816648); //2.7 //15
        // Not set: the division resting spring length is never used by this force (that code is
        // commented out), and 1.128 breaks the setter's assert(<= 1.0) in debug builds.
        // p_linear_force->SetMeinekeDivisionRestingSpringLength(division_separation);
        // p_linear_force->SetMeinekeSpringGrowthDuration(2); //2.7
        p_linear_force->SetCutOffLength(cut_off_length);
        p_linear_force->SetForceLawType("linear");
        simulator.AddForce(p_linear_force);

        // Ghost-node layer: one layer of ghosts, 2 x cell radius from the real cells, added where a
        // cell's Voronoi cell is not cut off and removed where they touch no real cell (replaces
        // GhostNodePositionModifier, GhostNodeAdderModifier and GhostNodeRemovalModifier).
        // Added BEFORE ContactInhibitionModifier so the free area/surface fractions use the
        // corrected ghost layer.
        MAKE_PTR(GhostNodeModifierMerged<2>, p_ghost_modifier);
        p_ghost_modifier->SetGhostDistanceFactor(2.0);    // ghosts kept this many cell radii from real cells
        p_ghost_modifier->SetFarCornerFactor(1.5);        // Voronoi corners beyond this many radii get a ghost
        p_ghost_modifier->SetMinGhostSpacingFactor(1.0);  // new ghosts at least this many radii from other ghosts
        p_ghost_modifier->SetDensityRadius(1.0);          // local density cap on new ghosts:
        p_ghost_modifier->SetMaxNodesWithinDensityRadius(4); // at most 4 nodes within 1.0 (UINT_MAX: off)
        simulator.AddSimulationModifier(p_ghost_modifier);

        MAKE_PTR(ContactInhibitionModifier<2>, p_contact_inhibition_modifier);
        simulator.AddSimulationModifier(p_contact_inhibition_modifier);

        // MAKE_PTR(GhostNodeRemovalModifier<2>, p_ghost_removal_modifier);
        // simulator.AddSimulationModifier(p_ghost_removal_modifier);

        // MAKE_PTR(GhostNodePositionModifier<2>, p_ghost_modifier);
        // simulator.AddSimulationModifier(p_ghost_modifier);

        // MAKE_PTR(GhostNodeAdderModifier<2>, p_ghost_adder_modifier);
        // simulator.AddSimulationModifier(p_ghost_adder_modifier);

        // output the cell data
        // cell_population.AddCellWriter<CellDataItemWriter>();
        cell_population.AddPopulationWriter<NodeLocationWriter>();
        // cell_population.AddCellWriter<CellContactInhibitionWriter>();

        boost::shared_ptr<CellDataItemWriter<2,2> > p1_writer(new CellDataItemWriter<2,2>("FreeAreaFraction"));
        cell_population.AddCellWriter(p1_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p2_writer(new CellDataItemWriter<2,2>("FreeSurfaceFraction"));
        cell_population.AddCellWriter(p2_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p3_writer(new CellDataItemWriter<2,2>("growth inhibited"));
        cell_population.AddCellWriter(p3_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p4_writer(new CellDataItemWriter<2,2>("Radius"));
        cell_population.AddCellWriter(p4_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p5_writer(new CellDataItemWriter<2,2>("target area"));
        cell_population.AddCellWriter(p5_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p6_writer(new CellDataItemWriter<2,2>("birth age"));
        cell_population.AddCellWriter(p6_writer);

        simulator.Solve();

    }

};

#endif /* TEST02MONOLAYERGROWTH_HPP_ */
