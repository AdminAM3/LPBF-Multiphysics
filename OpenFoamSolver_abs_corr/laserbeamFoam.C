/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2022 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    laserbeamFoam

Authors
    Tom Flint, UoM.
    Philip Cardiff, UCD.
    Gowthaman Parivendhan, UCD.
    Joe Robson, UoM.

Description
    Ray-Tracing heat source implementation with two phase incompressible VoF description of the metallic substrate and shielding gas phase.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"  // Include core fluid dynamics functionality
#include "interfaceCompression.H" // Tools for interface compression between two phases
#include "CMULES.H"  // Includes conservative MULES (Multidimensional Universal Limiter with Explicit Solution)
#include "EulerDdtScheme.H"  // Euler derivative schemes
#include "localEulerDdtScheme.H" // Localized Euler schemes for time derivatives
#include "CrankNicolsonDdtScheme.H"  // Crank-Nicolson scheme for numerical stability
#include "subCycle.H" // Sub-cycling capabilities for time-stepping
#include "immiscibleIncompressibleTwoPhaseMixture.H" // Handling two immiscible incompressible fluids
#include "noPhaseChange.H"  // Assumption of no phase change in the simulation
#include "incompressibleInterPhaseTransportModel.H"  // Transport models for phases
#include "pimpleControl.H"  // PIMPLE algorithm control
#include "pressureReference.H" // Reference pressure adjustments
#include "fvModels.H" // Finite volume models
#include "fvConstraints.H" // Constraints for finite volume models
#include "CorrectPhi.H" // Correction for flux calculations
#include "fvcSmooth.H" // Field value correction smoothing
#include "findLocalCell.H" // Utility to find cells in the mesh
#include "Polynomial.H" // Polynomial handling
#include "SortableList.H" // Utility for sorting lists

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    // Initialize and set up simulation based on root case and runtime environment
    #include "postProcess.H"

    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "initContinuityErrs.H"
    #include "createDyMControls.H"
    #include "createFields.H"
    #include "createFieldRefs.H"
    #include "initCorrectPhi.H"
    #include "createUfIfPresent.H"

    if (!LTS)
    {
        // Handle Courant number calculations for timestep stability if not using LTS (Local Time Stepping)
        #include "CourantNo.H"
        #include "setInitialDeltaT.H"
    }

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    Info<< "\nStarting time loop\n" << endl;
    // Time loop starts here, continuing until simulation end time is reached
    while (pimple.run(runTime))
    {
        // Read and update control settings per time step
        #include "readControls.H"
        #include "readDyMControls.H"

        // If using LTS, include file for setting time step size
        if (LTS)
        {
            #include "setRDeltaT.H"
        }
        // Otherwise, include files for Courant number, alpha Courant number, and setting time step size
        else
        {
            #include "CourantNo.H"
            #include "alphaCourantNo.H"
            #include "setDeltaT.H"
        }

        // Prepare the mesh and fields before mesh update
        fvModels.preUpdateMesh();

        // Store divergence of U from the previous mesh for mapping and corrections
        // Store divU from the previous mesh so that it can be mapped
        // and used in correctPhi to ensure the corrected phi has the
        // same divergence
        tmp<volScalarField> divU;

        if
        (
            correctPhi
         && !isType<twoPhaseChangeModels::noPhaseChange>(phaseChange)
         && mesh.topoChanged()
        )
        {
            // Construct and register divU for correctPhi
            divU = new volScalarField
            (
                "divU0",
                fvc::div(fvc::absolute(phi, U))
            );
        }

        // Update the mesh for topology change, mesh to mesh mapping
        bool topoChanged = mesh.update();

        // Do not apply previous time-step mesh compression flux
        // if the mesh topology changed
        if (topoChanged)
        {
            talphaPhi1Corr0.clear();
        }

        runTime++;

        // Print the current simulation time
        Info<< "Time = " << runTime.userTimeName() << nl << endl;

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            if (pimple.firstPimpleIter() || moveMeshOuterCorrectors)
            {
                if
                (
                    correctPhi
                 && !isType<twoPhaseChangeModels::noPhaseChange>(phaseChange)
                 && !divU.valid()
                )
                {
                    // Construct and register divU for correctPhi
                    divU = new volScalarField
                    (
                        "divU0",
                        fvc::div(fvc::absolute(phi, U))
                    );
                }

                // Move the mesh
                mesh.move();

                // If the mesh is changing, update the gravitational height field, MRF, correct the phase mixture, and check the mesh Courant number
                if (mesh.changing())
                {
                    gh = (g & mesh.C()) - ghRef;
                    ghf = (g & mesh.Cf()) - ghRef;

                    MRF.update();

                    if (correctPhi)
                    {
                        #include "correctPhi.H"
                    }

                    mixture.correct();

                    if (checkMeshCourantNo)
                    {
                        #include "meshCourantNo.H"
                    }
                }

                // Clear the divergence of velocity field
                divU.clear();
            }

            // Correct the finite volume models
            fvModels.correct();

            surfaceScalarField rhoPhi
            (
                IOobject
                (
                    "rhoPhi",
                    runTime.timeName(),
                    mesh
                ),
                mesh,
                dimensionedScalar(dimMass/dimTime, 0)
            );

            #include "alphaControls.H"
            #include "alphaEqnSubCycle.H" // frequent and fine-tuned updating of volume fraction fields

            #include "UpdateProps.H"
            #include "LaserHS.H"

            turbulence.correctPhasePhi();

            mixture.correct();

            #include "UEqn.H"
            #include "TEqn.H"

            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            // If turbulence correction is enabled, correct the turbulence
            if (pimple.turbCorr())
            {
                turbulence.correct();
            }
        }

        runTime.write();

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
