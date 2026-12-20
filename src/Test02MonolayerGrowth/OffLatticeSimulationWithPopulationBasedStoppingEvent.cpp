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

#include "OffLatticeSimulationWithPopulationBasedStoppingEvent.hpp"
#include "Debug.hpp"

bool OffLatticeSimulationWithPopulationBasedStoppingEvent::StoppingEventHasOccurred()
{
    // Stop if there are more than 1000 cells
    bool has_occurred = false;
    AbstractCellPopulation<2>& rCellPopulation = this->mrCellPopulation;
    // PRINT_VARIABLE(rCellPopulation.GetNumRealCells());
    unsigned num_cells = rCellPopulation.GetNumRealCells();
    if (num_cells >= 10000)
    {
        
        rCellPopulation.WriteResultsToFiles(this->mSimulationOutputDirectory+"/");

        // Call UpdateAtEndOfOutputTimeStep() on each modifier
        for (typename std::vector<boost::shared_ptr<AbstractCellBasedSimulationModifier<2> > >::iterator iter = mSimulationModifiers.begin();
              iter != mSimulationModifiers.end();
              ++iter)
        {
            (*iter)->UpdateAtEndOfOutputTimeStep(rCellPopulation);
        }
        has_occurred = true;

    }

    double current_time = SimulationTime::Instance()->GetTime();
    if (current_time > 0.0 && num_cells > 1 && false)
    {    
        // set a stopping condition based on the maximum displacement of the cells in the population
        double max_displacement = 0.0;
        double delta_t = SimulationTime::Instance()->GetTimeStep();
        // Iterate through all the nodes in the cell population (generic, works for both
        // node-based and vertex-based populations) and find the maximum displacement
        for (typename AbstractMesh<2, 2>::NodeIterator node_iter = rCellPopulation.rGetMesh().GetNodeIteratorBegin();
                node_iter != rCellPopulation.rGetMesh().GetNodeIteratorEnd();
                ++node_iter)
        {
            double displacement_i = delta_t * norm_2(node_iter->rGetAppliedForce());
            // PRINT_VARIABLE(displacement_i);
            if (displacement_i > max_displacement)
            {
                max_displacement = displacement_i;
            }
        }
        if (max_displacement < 1e-10)
        {
            rCellPopulation.WriteResultsToFiles(this->mSimulationOutputDirectory+"/");

            // Call UpdateAtEndOfOutputTimeStep() on each modifier
            for (typename std::vector<boost::shared_ptr<AbstractCellBasedSimulationModifier<2> > >::iterator iter = mSimulationModifiers.begin();
                iter != mSimulationModifiers.end();
                ++iter)
            {
                (*iter)->UpdateAtEndOfOutputTimeStep(rCellPopulation);
            }
            has_occurred = true;
        }
    }


    return has_occurred;

}

OffLatticeSimulationWithPopulationBasedStoppingEvent::OffLatticeSimulationWithPopulationBasedStoppingEvent(
        AbstractCellPopulation<2>& rCellPopulation)
    : OffLatticeSimulation<2>(rCellPopulation)
{
}


// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
CHASTE_CLASS_EXPORT(OffLatticeSimulationWithPopulationBasedStoppingEvent)
