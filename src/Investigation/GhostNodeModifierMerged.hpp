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

#ifndef GHOSTNODEMODIFIERMERGED_HPP_
#define GHOSTNODEMODIFIERMERGED_HPP_

#include "ChasteSerialization.hpp"
#include <boost/serialization/base_object.hpp>

#include "AbstractCellBasedSimulationModifier.hpp"

#include <climits>
#include <vector>

/**
 * Maintains a single layer of ghost nodes around the real cells of a Voronoi tessellation (VT)
 * model (MeshBasedCellPopulationWithGhostNodes), so that every real cell's Voronoi cell is cut
 * off at the cell's own edge, also for non-confluent tissue with rough boundaries, gaps between
 * fingers and holes.
 *
 * Ghost nodes do not push real cells (Chaste applies ghost forces to ghost nodes only); their
 * only role is to bound the Voronoi cells of the real cells next to them. The modifier therefore
 * places them geometrically, every timestep:
 *
 *  1. Remove every ghost node that is not a Delaunay neighbour of a real cell (it bounds no real
 *     cell's Voronoi cell).
 *  2. Snap: a ghost closer than mGhostDistanceFactor * r_j to a real cell j (radius r_j) is moved
 *     out to exactly that distance, so the Voronoi edge between them lies at the cell's edge
 *     (factor 2: the edge is the perpendicular bisector, at half the distance). If no position
 *     satisfies every nearby cell (a gap narrower than that), the ghost is removed.
 *  3. Add: for every real cell i, each corner of its Voronoi cell further than
 *     mFarCornerFactor * r_i from the cell centre, and the open side of a cell on the edge of the
 *     mesh, gets a ghost at mGhostDistanceFactor * r_i in that direction, provided it is at least
 *     mGhostDistanceFactor * r_j from every real cell j, at least mMinGhostSpacingFactor * r_i from
 *     other ghosts, and passes the local density cap (at most mMaxNodesWithinDensityRadius nodes
 *     within mDensityRadius).
 *
 * The mesh is rebuilt after step 2 if anything changed and after step 3 if anything was added.
 * No random numbers are used. Intended for use with the ghost spring stiffnesses set to 0 (so
 * ghosts move only here), and added before ContactInhibitionModifier (so the free area and
 * surface fractions see the corrected ghost layer). 2D only.
 */
template<unsigned DIM>
class GhostNodeModifierMerged : public AbstractCellBasedSimulationModifier<DIM,DIM>
{
    /** Needed for serialization. */
    friend class boost::serialization::access;
    /**
     * Boost Serialization method for archiving/checkpointing.
     *
     * @param archive  The boost archive.
     * @param version  The current version of this class.
     */
    template<class Archive>
    void serialize(Archive & archive, const unsigned int version)
    {
        archive & boost::serialization::base_object<AbstractCellBasedSimulationModifier<DIM,DIM> >(*this);
        archive & mGhostDistanceFactor;
        archive & mFarCornerFactor;
        archive & mMinGhostSpacingFactor;
        archive & mDensityRadius;
        archive & mMaxNodesWithinDensityRadius;
    }

    /** Ghosts are kept this many cell radii from every real cell. Default 2.0 (edge at the cell's edge). */
    double mGhostDistanceFactor;

    /** A Voronoi corner further than this many cell radii from the cell centre needs a ghost. Default 1.5. */
    double mFarCornerFactor;

    /** A new ghost must be at least this many cell radii (of the cell it is added for) from other ghosts. Default 1.0. */
    double mMinGhostSpacingFactor;

    /** Radius of the neighbourhood for the local density cap on new ghosts. Default 1.0. */
    double mDensityRadius;

    /**
     * A new ghost is only added if at most this many nodes (real and ghost, including ghosts added
     * earlier in the same timestep) lie within mDensityRadius of it. Default 4; UINT_MAX switches it off.
     */
    unsigned mMaxNodesWithinDensityRadius;

    /**
     * Steps 1 and 2: remove ghosts that touch no real cell, and snap ghosts that are too close to
     * a real cell (removing them if they cannot be placed).
     * @return whether any ghost was moved or removed
     */
    bool RemoveAndSnapGhostNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation);

    /**
     * Step 3: add ghosts where a real cell's Voronoi cell is not cut off.
     * @return whether any ghost was added
     */
    bool AddGhostNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation);

public:

    /** Default constructor. */
    GhostNodeModifierMerged();

    /** Destructor. */
    virtual ~GhostNodeModifierMerged();

    /** @param factor ghosts are kept this many cell radii from every real cell */
    void SetGhostDistanceFactor(double factor);

    /** @param factor Voronoi corners further than this many cell radii away get a ghost */
    void SetFarCornerFactor(double factor);

    /** @param factor minimum distance between a new ghost and other ghosts, in cell radii */
    void SetMinGhostSpacingFactor(double factor);

    /** @param densityRadius radius of the neighbourhood for the local density cap */
    void SetDensityRadius(double densityRadius);

    /** @param maxNodes maximum number of nodes within the density radius of a new ghost (UINT_MAX: off) */
    void SetMaxNodesWithinDensityRadius(unsigned maxNodes);

    /**
     * Overridden UpdateAtEndOfTimeStep() method: runs steps 1-3.
     *
     * @param rCellPopulation reference to the cell population
     */
    virtual void UpdateAtEndOfTimeStep(AbstractCellPopulation<DIM,DIM>& rCellPopulation);

    /**
     * Overridden SetupSolve() method: runs steps 1-3 once, so the first output already has a
     * proper ghost layer.
     *
     * @param rCellPopulation reference to the cell population
     * @param outputDirectory the output directory, relative to where Chaste output is stored
     */
    virtual void SetupSolve(AbstractCellPopulation<DIM,DIM>& rCellPopulation, std::string outputDirectory);

    /**
     * Steps 1-3, with the remeshing described in the class documentation.
     *
     * @param rCellPopulation reference to the cell population
     */
    void UpdateGhostNodes(AbstractCellPopulation<DIM,DIM>& rCellPopulation);

    /**
     * Overridden OutputSimulationModifierParameters() method.
     *
     * @param rParamsFile the file stream to which the parameters are output
     */
    void OutputSimulationModifierParameters(out_stream& rParamsFile);
};

#include "SerializationExportWrapper.hpp"
EXPORT_TEMPLATE_CLASS_SAME_DIMS(GhostNodeModifierMerged)

#endif /*GHOSTNODEMODIFIERMERGED_HPP_*/
