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
#include "CellBasedEventHandler.hpp"

// static const double M_HOLEWIDTH = 2.0;
// static const double M_HOLE_X_MIN = 2.0;
// static const double M_HOLE_X_MAX = 8.0;
// static const double M_HOLE_Y_MIN = 2.0;
// static const double M_HOLE_Y_MAX = 8.0;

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
      

            double growth_rate = 1.0/5.0;
            double initial_area = std::sqrt(3.0)/2.0;
            double initial_radius = std::sqrt(initial_area / M_PI);
            double initialisation_final_area = initial_area * (RandomNumberGenerator::Instance()->NormalRandomDeviate(2.0, 0.2));

            p_cell->SetBirthTime(SimulationTime::Instance()->GetTime());

            p_cell->InitialiseCellCycleModel();

            p_cell->GetCellData()->SetItem("final area", initialisation_final_area);
            p_cell->GetCellData()->SetItem("target area", initial_area);
            p_cell->GetCellData()->SetItem("growth rate", growth_rate);
            p_cell->GetCellData()->SetItem("birth age", 0.0);
            p_cell->GetCellData()->SetItem("IsVertexBased", 1.0);
            p_cell->GetCellData()->SetItem("IsBoundaryCell", 1.0);

            p_cell->GetCellData()->SetItem("growth inhibited", 0.0);
            p_cell->GetCellData()->SetItem("Radius", initial_radius);
            p_cell->GetCellData()->SetItem("Deformable Radius", initial_radius);
            p_cell->GetCellData()->SetItem("Initial_Area", initial_area);
            p_cell->GetCellData()->SetItem("cell age", 0.0);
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
    //  void CreateHoleInCellPopulation(AbstractCellPopulation<2>& rCellPopulation)
    // {
    //   for (AbstractCellPopulation<2>::Iterator cell_iter = rCellPopulation.Begin();
    //           cell_iter != rCellPopulation.End();
    //           ++cell_iter)
    //   {
    //       // Get the coordinates of this cell centre
    //       c_vector<double, 2> centre_of_cell = rCellPopulation.GetLocationOfCellCentre(*cell_iter);
    //       double x = centre_of_cell[0];
    //       double y = centre_of_cell[1];

    //       if ((fabs(y-x)<M_HOLEWIDTH) && (x>M_HOLE_X_MIN) && (x<M_HOLE_X_MAX) && (y>M_HOLE_Y_MIN) && (y<M_HOLE_Y_MAX))
    //       // if ((x>M_HOLE_X_MIN) && (x<M_HOLE_X_MAX))
    //       {   
    //           cell_iter->Kill();
    //       }
    //   }
      
    //   /* Need to remove the deleted cells and call update note this is usually
    //   * performed in the Solve() method of the simulation class.
    //   */

    //   dynamic_cast<VertexBasedCellPopulation<2>* >(&rCellPopulation)->RemoveDeadCells();
    //   dynamic_cast<VertexBasedCellPopulation<2>* >(&rCellPopulation)->Update();
    // }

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

        // Timing switch: true prints the per-phase table, the ReMesh timing report and the curved-edges modifier
        // timing report. Optional "-timing 0" / "-timing 1" on the command line overrides this default.
        bool print_timing_reports = false;
        if (CommandLineArguments::Instance()->OptionExists("-timing"))
        {
            print_timing_reports = (CommandLineArguments::Instance()->GetIntCorrespondingToOption("-timing") != 0);
        }

        // Spatial grid in the ReMesh T3 search (identical results, much faster). Optional "-t3_grid 0" turns it off,
        // which is only useful for checking that results match or for timing comparisons.
        bool use_t3_grid = true;
        if (CommandLineArguments::Instance()->OptionExists("-t3_grid"))
        {
            use_t3_grid = (CommandLineArguments::Instance()->GetIntCorrespondingToOption("-t3_grid") != 0);
        }


        // static const double end_time = 200; //28*24; // 28 days first 14 days and second 14 days can be separated 

        HoneycombVertexMeshGenerator generator(1, 1);
        boost::shared_ptr<MutableVertexMesh<2,2> > p_mesh = generator.GetMesh();


        // Create cell population
        std::vector<CellPtr> cells;
        GenerateCells(p_mesh->GetNumElements(), cells, false, p_beta, p_gamma);



        VertexBasedCellPopulation<2> cell_population(*p_mesh, cells);

        // CreateHoleInCellPopulation(cell_population);

        p_mesh->SetCellRearrangementThreshold(0.05);
        p_mesh->SetReMeshTimingEnabled(print_timing_reports);
        p_mesh->SetUseSpatialGridForT3Checks(use_t3_grid);

        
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
        // cell_population.AddPopulationWriter<TissueWidthWriter>();

        OffLatticeSimulationWithPopulationBasedStoppingEvent simulator(cell_population);
        simulator.SetOutputDirectory(output_name);
        // simulator.SetDt(0.00025);
        simulator.SetDt(dt);
        simulator.SetSamplingTimestepMultiple(sample_rate); // Every 4 hours
        simulator.SetEndTime(end_time);

        boost::shared_ptr<AbstractNumericalMethod<2,2> > p_method(new ForwardEulerNumericalMethod<2,2>());
        // p_method->SetUseAdaptiveTimestep(true);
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
        p_vertex_force->SetNagaiHondaCellBoundaryAdhesionEnergyParameter(5.0);

        simulator.AddForce(p_vertex_force);

        MAKE_PTR(ContactInhibitionModifier<2>, p_contact_inhibition_modifier);
        simulator.AddSimulationModifier(p_contact_inhibition_modifier);

        // VolumeTrackingModifier removed for speed: it calls rCellPopulation.Update() (a full ReMesh, ~1/3 of the run time)
        // straight after ContactInhibitionModifier's Update(), and nothing in this test reads the "volume" item it writes
        // (the read in FixedGrowthModelWithContactInhibition is commented out). Re-add it if that read is ever restored.
        // MAKE_PTR(VolumeTrackingModifier<2>, p_volume_tracking_modifier);
        // simulator.AddSimulationModifier(p_volume_tracking_modifier);

        MAKE_PTR(CurvedVertexEdgesModifierSimplified<2>, p_curved_edges_modifier);
        p_curved_edges_modifier->SetPrintTimingReport(print_timing_reports);
        simulator.AddSimulationModifier(p_curved_edges_modifier);

        // MAKE_PTR(JaggedVertexEdgesModifierSimplified<2>, p_curved_edges_modifier);
        // simulator.AddSimulationModifier(p_curved_edges_modifier);

        

        // output the cell data
        // cell_population.AddCellWriter<CellDataItemWriter>();
        cell_population.AddPopulationWriter<NodeLocationWriter>();
        // cell_population.AddCellWriter<CellContactInhibitionWriter>();

        // MAKE_PTR(NodeBoundryWriterModifier<2>, p_boundary_modifier);
        // p_boundary_modifier->SetOutputDirectory(output_name + "/results_from_time_0");
        // simulator.AddSimulationModifier(p_boundary_modifier);

        boost::shared_ptr<CellDataItemWriter<2,2> > p1_writer(new CellDataItemWriter<2,2>("FreeAreaFraction"));
        cell_population.AddCellWriter(p1_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p2_writer(new CellDataItemWriter<2,2>("FreeSurfaceFraction"));
        cell_population.AddCellWriter(p2_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p3_writer(new CellDataItemWriter<2,2>("growth inhibited"));
        cell_population.AddCellWriter(p3_writer);

        boost::shared_ptr<CellDataItemWriter<2,2> > p4_writer(new CellDataItemWriter<2,2>("Radius"));
        cell_population.AddCellWriter(p4_writer);

        // boost::shared_ptr<CellDataItemWriter<2,2> > p5_writer(new CellDataItemWriter<2,2>("final area"));
        // cell_population.AddCellWriter(p5_writer);

        // boost::shared_ptr<CellDataItemWriter<2,2> > p6_writer(new CellDataItemWriter<2,2>("birth age"));
        // cell_population.AddCellWriter(p6_writer);

        // boost::shared_ptr<CellDataItemWriter<2,2> > p7_writer(new CellDataItemWriter<2,2>("cell_area"));
        // cell_population.AddCellWriter(p7_writer);

        // boost::shared_ptr<CellDataItemWriter<2,2> > p8_writer(new CellDataItemWriter<2,2>("cell_perimeter"));
        // cell_population.AddCellWriter(p8_writer);

        // boost::shared_ptr<CellDataItemWriter<2,2> > p9_writer(new CellDataItemWriter<2,2>("volume"));
        // cell_population.AddCellWriter(p9_writer);

        // Per-phase timing breakdown (birth, ReMesh in population Update, forces, positions, modifiers, output)
        CellBasedEventHandler::Reset();
        p_mesh->ResetReMeshTimings();
        simulator.Solve();
        if (print_timing_reports)
        {
            CellBasedEventHandler::Headings();
            CellBasedEventHandler::Report();
            p_mesh->PrintReMeshTimingReport();
        }

    }

};

#endif /* TEST02MONOLAYERGROWTH_HPP_ */
