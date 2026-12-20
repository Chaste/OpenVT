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

#include "AbstractSimplePhaseBasedCellCycleModel.hpp"
#include "DifferentiatedCellProliferativeType.hpp"
#include "AbstractCentreBasedCellPopulation.hpp"

#include "FixedGrowthModelWithContactInhibition.hpp"
#include "Debug.hpp"

#include <iostream>

#include "RandomNumberGenerator.hpp"
#include <random>

template<class Archive>
void FixedGrowthModelWithContactInhibition::serialize(Archive & archive, const unsigned int version)
{
    // Archive cell-cycle model using serialization code from AbstractSimplePhaseBasedCellCycleModel
    archive & boost::serialization::base_object<AbstractSimplePhaseBasedCellCycleModel>(*this);
    archive & mIsVertexBased;
}

FixedGrowthModelWithContactInhibition::FixedGrowthModelWithContactInhibition()
    : AbstractSimplePhaseBasedCellCycleModel()
{
    // SetPhaseDurations();
    mPhaseTimer = 0.0;
    mLastCellAge = 0.0;
    mIsVertexBased = false;
    // mBeta = 1.0;  // Default threshold for area fraction below which growth is inhibited
    // mGamma = 1.0; // Default threshold for surface area fraction below which growth is inhibited
}

void FixedGrowthModelWithContactInhibition::ResetForDivision()
{
    AbstractCellCycleModel::ResetForDivision();
    mCurrentCellCyclePhase = G_ONE_PHASE;
    mPhaseTimer = 0.0;
    mLastCellAge = 0.0;
}

// void FixedGrowthModelWithContactInhibition::SetPhaseDurations()
// {
//     SetStemCellG1Duration(2.0);  
//     SetTransitCellG1Duration(2.0);
//     SetSDuration(3.0);
//     SetG2Duration(3.0);
//     SetMDuration(2.0);
//     SetMinimumGapDuration(3.0);
// }

void FixedGrowthModelWithContactInhibition::SetG1Duration()
{
    assert(mpCell != NULL);  // Make sure cell exists

    mG1Duration = 7.0;
}

AbstractCellCycleModel* FixedGrowthModelWithContactInhibition::CreateCellCycleModel()
{
    // Create a new cell-cycle model
    FixedGrowthModelWithContactInhibition* pCellCycleModel = new FixedGrowthModelWithContactInhibition();
    return pCellCycleModel;
}

void FixedGrowthModelWithContactInhibition::SetPhaseTimer(const double value) {
    mPhaseTimer = value;
}

double FixedGrowthModelWithContactInhibition::GetPhaseTimer()
{
    return mPhaseTimer;
}

void FixedGrowthModelWithContactInhibition::SetIsVertexBased(bool isVertexBased)
{
    mIsVertexBased = isVertexBased;
}

bool FixedGrowthModelWithContactInhibition::GetIsVertexBased() const
{
    return mIsVertexBased;
}

bool FixedGrowthModelWithContactInhibition::ReadyToDivide() {
    assert(mpCell != nullptr);
    if (!mReadyToDivide)
    {
        UpdateCellCyclePhase();
        if ((mCurrentCellCyclePhase == M_PHASE) )
        {
            mReadyToDivide = true;
            // if (mpCell->GetCellData()->GetItem("IsVertexBased") == 1.0 && mpCell->GetCellData()->GetItem("Num_Neighbours") < 5)
            // {
            //     mReadyToDivide = false;
            // }
        }
    }

    // If the cell is ready to divide, set the growth inhibited flag

    if (mpCell->GetCellData()->GetItem("FreeAreaFraction") < mpCell->GetCellData()->GetItem("p_beta") || mpCell->GetCellData()->GetItem("FreeSurfaceFraction") < mpCell->GetCellData()->GetItem("p_gamma"))
    {
        mpCell->GetCellData()->SetItem("growth inhibited", 1.0);
        mReadyToDivide = false;
    }
    else
    {
        mpCell->GetCellData()->SetItem("growth inhibited", 0.0);
    }

    if (mReadyToDivide && (mpCell->GetCellData()->GetItem("growth inhibited") == 0.0))
    {
        double daughter_area = 0.5 * mpCell->GetCellData()->GetItem("target area");
        mpCell->GetCellData()->SetItem("Radius", std::sqrt(daughter_area / M_PI));
        mpCell->GetCellData()->SetItem("cell age", 0.0);
        mpCell->GetCellData()->SetItem("target area", daughter_area);


    }
    return mReadyToDivide;

}

void FixedGrowthModelWithContactInhibition::UpdateCellCyclePhase()
{
    // if the population is a vertex based cell population, we will use a seperate calculation to determine the target area of the cell based on its current age and the final area it will reach at the end of its growth phase
    if (mpCell->GetCellData()->GetItem("IsVertexBased") == 1.0)
    {
        double growth_rate = mpCell->GetCellData()->GetItem("growth rate");
        double timeSinceBirth = GetAge();
        assert(timeSinceBirth >= 0);
        
        mPhaseTimer = mpCell->GetCellData()->GetItem("cell age");

        // At birth, set final area and birth age based on normal random variable
        if (mPhaseTimer < (SimulationTime::Instance()->GetTimeStep()))
        {
            double initial_area = 0.0;
            // use the "volume" cell data item kept up to date by VolumeTrackingModifier
            // initial_area = mpCell->GetCellData()->GetItem("volume");
            initial_area = mpCell->GetCellData()->GetItem("target area");
            // PRINT_VARIABLE(initial_area);

            double birth_time;
            do
            {
                birth_time = RandomNumberGenerator::Instance()->NormalRandomDeviate(1.0 / growth_rate, 0.2 / growth_rate);
            }
            while (birth_time <= 0.0);

            double final_area_i = initial_area + growth_rate * birth_time;
            mpCell->GetCellData()->SetItem("birth age", birth_time);
            mpCell->GetCellData()->SetItem("final area", final_area_i);
        }

        double dt = SimulationTime::Instance()->GetTimeStep();
        if (mPhaseTimer == 0.0)
        {
            mPhaseTimer = dt;
            // double current_volume = mpCell->GetCellData()->GetItem("volume");
            // mpCell->GetCellData()->SetItem("target area", current_volume);

        }
        else 
        {
            mPhaseTimer += (dt)*(1.0 - mpCell->GetCellData()->GetItem("growth inhibited"));
            mpCell->SetBirthTime(SimulationTime::Instance()->GetTime() - mPhaseTimer);
        }

        // PRINT_VARIABLE(mPhaseTimer);
        // PRINT_VARIABLE(mpCell->GetCellData()->GetItem("volume"));
        // PRINT_VARIABLE(mpCell->GetCellData()->GetItem("target area"));
        // PRINT_VARIABLE(mpCell->GetCellData()->GetItem("target area")/mpCell->GetCellData()->GetItem("volume"));

        double cell_birth_age = mpCell->GetCellData()->GetItem("birth age");
        double final_area = mpCell->GetCellData()->GetItem("final area");

        // mPhaseTimer = std::min(mPhaseTimer, cell_birth_age);
        SetPhaseTimer(mPhaseTimer);
        mpCell->GetCellData()->SetItem("cell age", mPhaseTimer);

        double prefered_area = mpCell->GetCellData()->GetItem("target area");
        prefered_area = std::min(final_area, prefered_area + growth_rate * dt * (1.0 - mpCell->GetCellData()->GetItem("growth inhibited"))); 
        // prefered_area = std::min(final_area, prefered_area + growth_rate * dt); 
        mpCell->GetCellData()->SetItem("target area", prefered_area);
        
        double cells_radius = std::sqrt(prefered_area/M_PI);
        mpCell->GetCellData()->SetItem("Radius", cells_radius);

        // Select the correct phase (this was missing, so cells never reached M_PHASE and divided again)
        if (mpCell->GetCellProliferativeType()->IsType<DifferentiatedCellProliferativeType>())
        {
            mCurrentCellCyclePhase = G_ZERO_PHASE;
        }
        else if (mPhaseTimer >= cell_birth_age)
        {
            mCurrentCellCyclePhase = M_PHASE;
        }
        else
        {
            mCurrentCellCyclePhase = G_ONE_PHASE;
        }
    }
    else
    {
        // TRACE("Error");

        double timeSinceBirth = GetAge();
        assert(timeSinceBirth >= 0);
        
        mPhaseTimer = mpCell->GetCellData()->GetItem("cell age");
        double growth_rate = mpCell->GetCellData()->GetItem("growth rate");
        assert(growth_rate > 0.0);

        // At birth, set final area and birth age based on normal random variable
        if (mPhaseTimer < (SimulationTime::Instance()->GetTimeStep()))
        {
            double initial_radius = mpCell->GetCellData()->GetItem("Radius");
            double initial_area = M_PI * initial_radius * initial_radius;
            mPhaseTimer = 0.0;

            double birth_time;
            do
            {
                birth_time = RandomNumberGenerator::Instance()->NormalRandomDeviate(1.0 / growth_rate, 0.2 / growth_rate);
            }
            while (birth_time <= 0.0);

            double final_area_i = initial_area + growth_rate * birth_time;
            mpCell->GetCellData()->SetItem("birth age", birth_time);
            mpCell->GetCellData()->SetItem("final area", final_area_i);
        }
        
        if (mPhaseTimer <= 0.0)
        {
            mPhaseTimer = SimulationTime::Instance()->GetTimeStep();
        }
        else 
        {

            mPhaseTimer += (SimulationTime::Instance()->GetTimeStep())*(1.0 - mpCell->GetCellData()->GetItem("growth inhibited"));
            mpCell->SetBirthTime(SimulationTime::Instance()->GetTime() - mPhaseTimer);
        }

        double cell_birth_age = mpCell->GetCellData()->GetItem("birth age");
        double final_area = mpCell->GetCellData()->GetItem("final area");
        double initial_area = final_area - growth_rate * cell_birth_age;

        mPhaseTimer = std::min(mPhaseTimer, cell_birth_age);
        SetPhaseTimer(mPhaseTimer);
        mpCell->GetCellData()->SetItem("cell age", mPhaseTimer);

        double prefered_area = std::min(final_area, initial_area + growth_rate * mPhaseTimer);
        double cells_radius = std::sqrt(prefered_area / M_PI);
        mpCell->GetCellData()->SetItem("target area", prefered_area);
        

        mpCell->GetCellData()->SetItem("Radius", cells_radius);


        // Select the correct phase
        if (mpCell->GetCellProliferativeType()->IsType<DifferentiatedCellProliferativeType>())
        {
            mCurrentCellCyclePhase = G_ZERO_PHASE;
        }
        else if (mPhaseTimer >= cell_birth_age)
        {
            mCurrentCellCyclePhase = M_PHASE;
        }
        else
        {
            mCurrentCellCyclePhase = G_ONE_PHASE;
        }
    }

}

#include "SerializationExportWrapperForCpp.hpp"
CHASTE_CLASS_EXPORT(FixedGrowthModelWithContactInhibition)
