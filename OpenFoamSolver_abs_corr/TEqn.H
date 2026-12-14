{
    int iter = 0;
    dimensionedScalar residual("residual",dimensionSet(0, 0, 0, 0, 0),scalar(1.0));
    dimensionedScalar meanResidual("meanResidual",dimensionSet(0, 0, 0, 0, 0),scalar(1.0));
    dimensionedScalar Tresidual("Tresidual",dimensionSet(0, 0, 0, 0, 0),scalar(1.0));

    TRHS *= 0.0;

    const volScalarField rhoCp(rho*cp);
    // rhophicp interpolates to the faces of the control volumes.
    const surfaceScalarField rhophicp(fvc::interpolate(cp)*rhoPhi);

    do
    {
        iter++;
        epsilon1.storePrevIter();
        T.storePrevIter();
        TRHS = LatentHeat*((fvc::ddt(rho,epsilon1) + fvc::div(rhoPhi, epsilon1)));

        // calculate the velocity gradient and the stress tensor.
        //const volTensorField gradU(fvc::grad(U));
        // calculates the heat due to evaporation using latent heat of vaporization, molar mass (Mm), and other thermophysical constants.
        //volTensorField tau(((mixture.mu()*gradU) + (mixture.mu()*gradU.T()))-((2.0/3.0)*mixture.mu()*(fvc::div(phi))*I));

        volScalarField T_clamped = max(min(T, Tvap*1.4),TL);

        Qv = (a_vap_1 * T_clamped + b_vap_1) * 0.82*LatentHeatVap*Mm/Foam::pow(Mm*2*M_PI*R*T_clamped, 0.5)/0.59 * pVap + (1 - (a_vap_1 * T_clamped + b_vap_1)) * 0.82*LatentHeatVap_2*Mm/Foam::pow(Mm*2*M_PI*R*T_clamped, 0.5)/0.59 * pVap;
        Q_convective = h_c * (T - T_ref);
        Q_radiative = Stefan_Bolzmann_cst * Emissivity_m * (Foam::pow(T,4) - Foam::pow(T_ref,4));


        //  a damping factor to stabilize the numerical solution, especially in regions with large density differences.
        if (damperSwitch)
        {
        //     thermalDamper = 2.0*(rhoCp)/(rho1*cp1 + rho2*cp2);
        forAll( mesh.C(), celli)
        {

            if (T[celli] <= Tsolidus1.value())
            {
                // If T <= Tsolidus1, use polycp_m1
                thermalDamper[celli]=2.0*rhoCp[celli]/((rho1.value()*polycp_m1.value(T[celli]))+(rho2.value()*polycp_g.value(T[celli])));
            }
            else if (T[celli] > Tsolidus1.value() && T[celli] <= Tliquidus1.value())
            {
                // If Tsolidus1 < T <= Tliquidus1, use polycp_m2
                thermalDamper[celli]=2.0*rhoCp[celli]/((rho1.value()*polycp_m2.value(T[celli]))+(rho2.value()*polycp_g.value(T[celli])));
            }
            else
            {
                // If Tliquidus1 < T, use polycp_m3
                thermalDamper[celli]=2.0*rhoCp[celli]/((rho1.value()*polycp_m3.value(T[celli]))+(rho2.value()*polycp_g.value(T[celli])));
            }

        }


        }

        fvScalarMatrix  TEqn
        (
            fvm::ddt(rhoCp,T)
            + fvm::div(rhophicp, T)
            - fvm::Sp(fvc::ddt(rhoCp) + fvc::div(rhophicp), T)
            - fvm::laplacian(kappa, T)
            //     -(tau && gradU) //Viscous dissipation
            ==
            fvModels.source(rhoCp,T) + (Deposition) - (Qv + Q_convective + Q_radiative)*mag(gradAlpha)*thermalDamper - (TRHS)
        );

        TEqn.relax();
        fvConstraints.constrain(TEqn);

        TEqn.solve();

        Tcorr = (TLiquidus-TSolidus)*epsilon1+TSolidus;

        epsilon1 = max(min(epsilon1+(epsilonRel*cp/LatentHeat)*(T-Tcorr),scalar(1)),scalar(0));
        epsilon1.correctBoundaryConditions();

        residual = gMax(mag(epsilon1.primitiveField()-epsilon1.prevIter().primitiveField()));

        meanResidual = gSum(mag(epsilon1.primitiveField()-epsilon1.prevIter().primitiveField())*mesh.V())/gSum(mesh.V().field());

        Info<< "Correcting epsilon1, mean residual = " << meanResidual.value()
            << ", max residual = " << residual.value()
            << endl;

        // ddte1 = fvc::ddt(epsilon1);
    }
    while ((iter < minTCorr || (residual > epsilonTol) ) && iter <= maxTCorr );

    T.correctBoundaryConditions();

    gradT = fvc::grad(T);
}





