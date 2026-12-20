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
#include "VolumeTrackingModifier.hpp"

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

#include "CurvedVertexEdgesModifierSimplified.hpp"
#include "VertexBoundaryRefinementModifier.hpp"
#include "NodeBoundryWriterModifier.hpp"
#include "JaggedVertexEdgesModifierSimplified.hpp"



#include "AbstractNumericalMethod.hpp"
#include "ForwardEulerNumericalMethod.hpp"

class Test02aMonlayerGrowth : public AbstractCellBasedWithTimingsTestSuite
{
private:

    /*
     * This is a helper method to generate cells and is used in all simulations.
     */ 
    void GenerateCells(unsigned num_cells, std::vector<CellPtr>& rCells, bool randomiseBirthTime, double p_beta, double p_gamma)
    {
        MAKE_PTR(WildTypeCellMutationState, p_state);
        MAKE_PTR(TransitCellProliferativeType, p_transit_type);
        MAKE_PTR(StemCellProliferativeType, p_stem_type);

        for (unsigned i=0; i<num_cells; i++)
        {
            //UniformlyDistributedCellCycleModel* p_cycle_model = new UniformlyDistributedCellCycleModel();
            // FixedDurationCellCycleModelWithGrowthInhibition* p_cycle_model = new FixedDurationCellCycleModelWithGrowthInhibition();
            FixedGrowthModelWithContactInhibition* p_cycle_model = new FixedGrowthModelWithContactInhibition();
            p_cycle_model->SetDimension(2);
            p_cycle_model->SetIsVertexBased(true);

            CellPtr p_cell(new Cell(p_state, p_cycle_model));
            p_cell->SetCellProliferativeType(p_stem_type);
      

            double growth_rate = 10*1.0/5.0;
            double final_area_i = -1.0;
            while (final_area_i <= 0.0)
            {
                // std::random_device rd;
                // std::mt19937 gen(rd());
                // std::normal_distribution<double> dist(2.0, 0.4);
                // final_area_i = dist(gen);
                final_area_i = RandomNumberGenerator::Instance()->NormalRandomDeviate(2.0, (0.2));
                // PRINT_VARIABLE(final_area_i);
            }
            double initial_area = 0.5*final_area_i;
            // double birth_time = (final_area_i - initial_area)/growth_rate;
            double birth_time = 9.0;
            

            // birth_time = 10.0;
            p_cell->SetBirthTime(birth_time);
            // p_cycle_model->SetPhaseTimer(birth_time);
            // p_cycle_model->SetFreeAreaFraction(p_beta);
            // p_cycle_model->SetFreeSurfaceFraction(p_gamma);

            p_cell->InitialiseCellCycleModel();

            // Set Target Area so dont need to use a growth model in vertex simulations
            p_cell->GetCellData()->SetItem("final area", final_area_i);

            p_cell->GetCellData()->SetItem("target area", std::sqrt(3.0)/2.0); // 0.86602540378
            // p_cell->GetCellData()->SetItem("target area", 0.5); // 0.86602540378
            // p_cell->GetCellData()->SetItem("volume", 0.5*final_area_i);
            
            // p_cell->GetCellData()->SetItem("growth rate", 0.2); //0.1
            p_cell->GetCellData()->SetItem("growth rate", growth_rate); //0.9116

            p_cell->GetCellData()->SetItem("birth age", 10.0);
            p_cell->GetCellData()->SetItem("IsVertexBased", 1.0);
            p_cell->GetCellData()->SetItem("IsBoundaryCell", 1.0);

            p_cell->GetCellData()->SetItem("growth inhibited", 0.0);
            p_cell->GetCellData()->SetItem("Radius", initial_area);
            p_cell->GetCellData()->SetItem("Deformable Radius", initial_area);
            p_cell->GetCellData()->SetItem("Initial_Area", initial_area);

            // p_cell->GetCellData()->SetItem("Initial_Radius", 0.35);
            p_cell->GetCellData()->SetItem("cell age", birth_time);
            p_cell->GetCellData()->SetItem("FreeSurfaceFraction", 1.0);
            p_cell->GetCellData()->SetItem("FreeAreaFraction", 1.0);
            p_cell->GetCellData()->SetItem("p_beta", p_beta);
            p_cell->GetCellData()->SetItem("p_gamma", p_gamma);

            p_cell->GetCellData()->SetItem("cell_area", 0.0);
            p_cell->GetCellData()->SetItem("cell_perimeter", 0.0);

            p_cell->GetCellData()->SetItem("Num_Neighbours", 0.0);



            rCells.push_back(p_cell);

        }
     }

public:

    /*
     * Simulate growth of a tissue monolayer without diffusion. Starts with a single cell
     */
    void Test2DMonolayerWithoutDiffusionSingleCell()
    {
        // reset the random number generator
        double random_seed;
        try
        {
          TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-random_seed"));
          random_seed = CommandLineArguments::Instance()->GetDoubleCorrespondingToOption("-random_seed");
        }
        catch(const std::exception& e)
        {
          random_seed = 0.0;
        }
        RandomNumberGenerator::Instance()->Reseed(random_seed);

        TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-p_beta"));
        double p_beta = CommandLineArguments::Instance()->GetDoubleCorrespondingToOption("-p_beta");

        TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-p_gamma"));
        double p_gamma = CommandLineArguments::Instance()->GetDoubleCorrespondingToOption("-p_gamma");

        TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-end_time"));
        double end_time = CommandLineArguments::Instance()->GetDoubleCorrespondingToOption("-end_time");

        TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-sample_rate"));
        double sample_rate = CommandLineArguments::Instance()->GetDoubleCorrespondingToOption("-sample_rate");

        TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-output_name"));
        std::string output_name = CommandLineArguments::Instance()->GetStringCorrespondingToOption("-output_name");

        TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-cut_off_length"));
        double cut_off_length = CommandLineArguments::Instance()->GetDoubleCorrespondingToOption("-cut_off_length");

        TS_ASSERT(CommandLineArguments::Instance()->OptionExists("-dt"));
        double dt = CommandLineArguments::Instance()->GetDoubleCorrespondingToOption("-dt");

        

        // static const double end_time = 200; //28*24; // 28 days first 14 days and second 14 days can be separated 

        HoneycombVertexMeshGenerator generator(20, 2);
        boost::shared_ptr<MutableVertexMesh<2,2> > p_mesh = generator.GetMesh();


        // Create cell population
        std::vector<CellPtr> cells;
        GenerateCells(p_mesh->GetNumElements(), cells, false, p_beta, p_gamma);


        // specify the cells location, around a circle of radius 10
        double radius = 10.0;
        for (unsigned i = 0; i < cells.size(); ++i)
        {
            double angle = 2.0 * M_PI * i / cells.size();
            double x = radius * cos(angle);
            double y = radius * sin(angle);
            cells[i]->SetPosition(x, y);
        }
        
        VertexBasedCellPopulation<2> cell_population(*p_mesh, cells);
        p_mesh->SetCellRearrangementThreshold(0.05);

        
        // std::vector<double> cell_1 = {0.0, 0.0};
        // Node<2> node1(0, cell_1.data(), false);
        // p_mesh->AddNode(&node1);

        // p_mesh->SetMaximumInteractionDistance(1.1*cut_off_length);

        // MeshBasedCellPopulationWithGhostNodes<2> cell_population(*p_mesh, cells);




        cell_population.AddCellWriter<CellIdWriter>();
        cell_population.AddCellWriter<CellAgesWriter>();
        cell_population.AddCellWriter<CellMutationStatesWriter>();
        cell_population.AddCellWriter<CellVolumesWriter>();
        // cell_population.AddCellWriter<CellContactInhibitionWriter>();
        cell_population.AddPopulationWriter<TissueWidthWriter>();

        OffLatticeSimulationWithPopulationBasedStoppingEvent simulator(cell_population);
        simulator.SetOutputDirectory(output_name);
        // simulator.SetDt(0.00025);
        simulator.SetDt(dt);
        simulator.SetSamplingTimestepMultiple(sample_rate); // Every 4 hours
        simulator.SetEndTime(end_time);

        boost::shared_ptr<AbstractNumericalMethod<2,2> > p_method(new ForwardEulerNumericalMethod<2,2>());
        p_method->SetUseAdaptiveTimestep(true);
        simulator.SetNumericalMethod(p_method);

        simulator.SetOutputDivisionLocations(true);

        // Create a force law and pass it to the simulation 
        MAKE_PTR(NagaiHondaForce<2>, p_vertex_force);
        // p_vertex_force->SetNagaiHondaDeformationEnergyParameter(20.5*100);
        // p_vertex_force->SetNagaiHondaMembraneSurfaceEnergyParameter(20.5*10);
        // // p_vertex_force->SetNagaiHondaTargetAreaParameter(0.5*sqrt(3.0)); 

        // // So no difference between cells cell and cell boundary
        // p_vertex_force->SetNagaiHondaCellCellAdhesionEnergyParameter(0.0);
        // p_vertex_force->SetNagaiHondaCellBoundaryAdhesionEnergyParameter(0.0);

        double vertex_time_scale = 0.35;
        p_vertex_force->SetNagaiHondaDeformationEnergyParameter(vertex_time_scale*100.0); //100.0
        p_vertex_force->SetNagaiHondaMembraneSurfaceEnergyParameter(vertex_time_scale*1.0); // 10.0
        // p_vertex_force->SetNagaiHondaTargetAreaParameter(1.0); 
        // p_vertex_force->SetNagaiHondaTargetPerimeterParameter(4.0);
        // So no difference between cells cell and cell boundary
        p_vertex_force->SetNagaiHondaCellCellAdhesionEnergyParameter(5.0);
        p_vertex_force->SetNagaiHondaCellBoundaryAdhesionEnergyParameter(10.0);

        simulator.AddForce(p_vertex_force);

        MAKE_PTR(ContactInhibitionModifier<2>, p_contact_inhibition_modifier);
        simulator.AddSimulationModifier(p_contact_inhibition_modifier);

        // keeps the "volume" cell data item up to date, used by FixedGrowthModelWithContactInhibition
        MAKE_PTR(VolumeTrackingModifier<2>, p_volume_tracking_modifier);
        simulator.AddSimulationModifier(p_volume_tracking_modifier);

        MAKE_PTR(CurvedVertexEdgesModifierSimplified<2>, p_curved_edges_modifier);
        simulator.AddSimulationModifier(p_curved_edges_modifier);

        // MAKE_PTR(JaggedVertexEdgesModifierSimplified<2>, p_curved_edges_modifier);
        // simulator.AddSimulationModifier(p_curved_edges_modifier);

        

        // output the cell data
        // cell_population.AddCellWriter<CellDataItemWriter>();
        cell_population.AddPopulationWriter<NodeLocationWriter>();
        // cell_population.AddCellWriter<CellContactInhibitionWriter>();

        MAKE_PTR(NodeBoundryWriterModifier<2>, p_boundary_modifier);
        p_boundary_modifier->SetOutputDirectory(output_name + "/results_from_time_0");
        simulator.AddSimulationModifier(p_boundary_modifier);

        boost::shared_ptr<CellDataItemWriter<2,2> > p1_writer(new CellDataItemWriter<2,2>("FreeAreaFraction"));
        cell_population.AddCellWriter(p1_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p2_writer(new CellDataItemWriter<2,2>("FreeSurfaceFraction"));
        cell_population.AddCellWriter(p2_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p3_writer(new CellDataItemWriter<2,2>("growth inhibited"));
        cell_population.AddCellWriter(p3_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p4_writer(new CellDataItemWriter<2,2>("Radius"));
        cell_population.AddCellWriter(p4_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p5_writer(new CellDataItemWriter<2,2>("final area"));
        cell_population.AddCellWriter(p5_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p6_writer(new CellDataItemWriter<2,2>("birth age"));
        cell_population.AddCellWriter(p6_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p7_writer(new CellDataItemWriter<2,2>("cell_area"));
        cell_population.AddCellWriter(p7_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p8_writer(new CellDataItemWriter<2,2>("cell_perimeter"));
        cell_population.AddCellWriter(p8_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p9_writer(new CellDataItemWriter<2,2>("volume"));
        cell_population.AddCellWriter(p9_writer);

        simulator.Solve();

    }

};

#endif /* TEST02MONOLAYERGROWTH_HPP_ */
