#include "createRDeltaT.H"
//#include "searchableOctree.H"

//auto cellOctreePtr = new searchableOctree(mesh);

dimensionedScalar deltaN=1e-8/pow(average(mesh.V()), 1.0/3.0);

Info<< "Reading field p_rgh\n" << endl;
volScalarField p_rgh
(
    IOobject
    (
        "p_rgh",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field Temperature\n" << endl;
volScalarField T
(
    IOobject
    (
        "T",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

#include "createPhi.H"


Info<< "Reading phaseProperties\n" << endl;
immiscibleIncompressibleTwoPhaseMixture mixture(U, phi);

autoPtr<twoPhaseChangeModel> phaseChangePtr
(
    twoPhaseChangeModel::New(mixture)
);


// Need to store rho for ddt(rho, U)
volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT
    ),
    mixture.rho()
);
rho.oldTime();




#include "readGravitationalAcceleration.H"
#include "readhRef.H"
#include "gh.H"


volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    p_rgh + rho*gh
);

pressureReference pressureReference(p, p_rgh, pimple.dict());

if (p_rgh.needReference())
{
    p += dimensionedScalar
         (
             "p",
             p.dimensions(),
             pressureReference.refValue()
             - getRefCellValue(p, pressureReference.refCell())
         );
    p_rgh = p - rho*gh;
}

mesh.schemes().setFluxRequired(p_rgh.name());

volScalarField& alpha1(mixture.alpha1());
mesh.schemes().setFluxRequired(alpha1.name());

// surfaceScalarField mySigma
// (
//     IOobject
//     (
//         "surfaceTensionForce",
//         runTime.timeName(),
//         mesh,
//         IOobject::READ_IF_PRESENT,
//         IOobject::AUTO_WRITE
//     ),
//     mixture.surfaceTensionForce()
// );



IOdictionary transportProperties_metal
(
    IOobject
    (
        "physicalProperties.metal",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

IOdictionary transportProperties_gas
(
    IOobject
    (
        "physicalProperties.gas",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

IOdictionary phaseProperties
(
    IOobject
    (
        "phaseProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

// Read laser properties
const IOdictionary LaserProperties
(
    IOobject
    (
        "LaserProperties",    // dictionary name
        runTime.constant(),     // dict is found in "constant"
        mesh,                   // registry for the dict
        IOobject::MUST_READ,    // must exist, otherwise failure
        IOobject::NO_WRITE      // dict is only read by the solver
    )
);

// dimensionedScalar cp1("cp1",dimensionSet(0, 2, -2, -1, 0),transportProperties_metal.lookup("cp"));
// dimensionedScalar cp2("cp2",dimensionSet(0, 2, -2, -1, 0),transportProperties_gas.lookup("cp"));

// dimensionedScalar cp1solid("cp1solid",dimensionSet(0, 2, -2, -1, 0),transportProperties_metal.lookup("cpsolid"));
// dimensionedScalar cp2solid("cp2solid",dimensionSet(0, 2, -2, -1, 0),transportProperties_gas.lookup("cpsolid"));

// dimensionedScalar kappa1("kappa1",dimensionSet(1, 1, -3, -1, 0),transportProperties_metal.lookup("kappa"));
// dimensionedScalar kappa2("kappa2",dimensionSet(1, 1, -3, -1, 0),transportProperties_gas.lookup("kappa"));

// dimensionedScalar kappa1solid("kappa1solid",dimensionSet(1, 1, -3, -1, 0),transportProperties_metal.lookup("kappasolid"));
// dimensionedScalar kappa2solid("kappa2solid",dimensionSet(1, 1, -3, -1, 0),transportProperties_gas.lookup("kappasolid"));

dimensionedScalar Tsolidus1("Tsolidus1",dimensionSet(0, 0, 0, 1, 0),transportProperties_metal.lookup("Tsolidus"));
dimensionedScalar Tsolidus2("Tsolidus2",dimensionSet(0, 0, 0, 1, 0),transportProperties_gas.lookup("Tsolidus"));

dimensionedScalar Tliquidus1("Tliquidus1",dimensionSet(0, 0, 0, 1, 0),transportProperties_metal.lookup("Tliquidus"));
dimensionedScalar Tliquidus2("Tliquidus2",dimensionSet(0, 0, 0, 1, 0),transportProperties_gas.lookup("Tliquidus"));

dimensionedScalar LatentHeat1("LatentHeat1",dimensionSet(0, 2, -2, 0, 0),transportProperties_metal.lookup("LatentHeat"));
dimensionedScalar LatentHeat2("LatentHeat2",dimensionSet(0, 2, -2, 0, 0),transportProperties_gas.lookup("LatentHeat"));

dimensionedScalar beta1("beta1",dimensionSet(0, 0, 0, -1, 0),transportProperties_metal.lookup("beta"));
dimensionedScalar beta2("beta2",dimensionSet(0, 0, 0, -1, 0),transportProperties_gas.lookup("beta"));

// dimensionedScalar Marangoni_Constant("Marangoni_Constant",dimensionSet(1, 0, -2, -1, 0),phaseProperties.lookup("dsigmadT"));
dimensionedScalar p0("p0",dimensionSet(1,-1,-2,0,0,0,0),phaseProperties.lookup("p0"));//atmospheric pressure
//dimensionedScalar Rp("Rp",dimensionSet(0,0,0,0,0,0,0),phaseProperties.lookup("Rp"));//recoil pressure coef
dimensionedScalar Tvap("Tvap",dimensionSet(0, 0, 0, 1, 0),phaseProperties.lookup("Tvap"));
dimensionedScalar TL("TL",dimensionSet(0, 0, 0, 1, 0),phaseProperties.lookup("TL"));
dimensionedScalar TH("TH",dimensionSet(0, 0, 0, 1, 0),phaseProperties.lookup("TH"));
dimensionedScalar Mm("Mm",dimensionSet(1, 0, 0, 0, -1),phaseProperties.lookup("Mm"));
dimensionedScalar LatentHeatVap("LatentHeatVap",dimensionSet(0, 2, -2, 0, 0),phaseProperties.lookup("LatentHeatVap"));
dimensionedScalar h_c("h_c",dimensionSet(1, 0, -3, -1, 0),phaseProperties.lookup("h_c"));
dimensionedScalar Emissivity_m("Emissivity_m",dimensionSet(0, 0, 0, 0, 0),phaseProperties.lookup("Emissivity_m"));
dimensionedScalar y_substrate("y_substrate",dimensionSet(0, 1, 0, 0, 0),phaseProperties.lookup("y_substrate"));
const scalar y_powder_max(phaseProperties.lookupOrDefault<scalar>("y_powder_max", 2.0e-4));
Polynomial<8> polymix(phaseProperties.lookup("polymix"));
Polynomial<8> polykappa_powder(phaseProperties.lookup("polykappa_powder"));



dimensionedScalar R ("R", dimensionSet(1,2,-2,-1,-1,0,0),8.314);
dimensionedScalar Stefan_Bolzmann_cst ("Stefan_Bolzmann_cst", dimensionSet(1, 0, -3, -4,0,0,0),5.67e-8);
dimensionedScalar T_ref ("T_ref", dimensionSet(0, 0, 0, 1,0,0,0),300.0);



Polynomial<8> polykappa_m1(transportProperties_metal.lookup("poly_kappa1"));
Polynomial<8> polykappa_m2(transportProperties_metal.lookup("poly_kappa2"));
Polynomial<8> polykappa_m3(transportProperties_metal.lookup("poly_kappa3"));
Polynomial<8> polykappa_g(transportProperties_gas.lookup("poly_kappa"));

Polynomial<8> polycp_m1(transportProperties_metal.lookup("poly_cp1"));
Polynomial<8> polycp_m2(transportProperties_metal.lookup("poly_cp2"));
Polynomial<8> polycp_m3(transportProperties_metal.lookup("poly_cp3"));
Polynomial<8> polycp_g(transportProperties_gas.lookup("poly_cp"));

// Read the polynomial for Marangoni_Constant from phaseProperties
Polynomial<8> MarangoniPoly(phaseProperties.lookup("poly_dsigmadT"));


// smooth recoil pressure
const scalar R_vap(phaseProperties.lookupOrDefault<scalar>("R_vap", 600.0));
Polynomial<8> RecoilPressurePoly(phaseProperties.lookup("RecoilPressurePoly"));

const Switch vap_circle_flag(phaseProperties.lookupOrDefault<Switch>("vap_circle_flag", true));
const scalar f_element_1(phaseProperties.lookupOrDefault<scalar>("f_element_1", 1.0));
dimensionedScalar Tvap_2("Tvap_2",dimensionSet(0, 0, 0, 1, 0),phaseProperties.lookup("Tvap_2"));
dimensionedScalar Mm_2("Mm_2",dimensionSet(1, 0, 0, 0, -1),phaseProperties.lookup("Mm_2"));
dimensionedScalar LatentHeatVap_2("LatentHeatVap_2",dimensionSet(0, 2, -2, 0, 0),phaseProperties.lookup("LatentHeatVap_2"));
dimensionedScalar a_vap_1("a_vap_1",dimensionSet(0, 0, 0, -1, 0),phaseProperties.lookup("a_vap_1"));
dimensionedScalar b_vap_1("b_vap_1",dimensionSet(0, 0, 0, 0, 0),phaseProperties.lookup("b_vap_1"));



// scalar Energy_Correction = 1.0;
scalar y_init_last(LaserProperties.lookupOrDefault<scalar>("y_init_last", 1.525e-4));
scalar pVap_total_last_step = 0.0;
scalar Energy_Correction = 1.0;

static List<Tuple2<scalar, scalar>> pVap_total_history;



volScalarField cp
(
    IOobject
    (
        "cp",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("cp",dimensionSet(0, 2, -2, -1, 0),0.0)
);
// cp=alpha1*cp1 + (1.0-alpha1)*cp2;


volScalarField kappa
(
    IOobject
    (
        "kappa",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("kappa",dimensionSet(1, 1, -3, -1, 0),0.0)
);

// kappa=alpha1*kappa1 + (1.0-alpha1)*kappa2;
volScalarField Marangoni_Constant
(
    IOobject
    (
        "Marangoni_Constant",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Marangoni_Constant", dimensionSet(1, 0, -2, -1, 0), 0.0)
);




volScalarField pVap
(
    IOobject
    (
        "pVap",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("0", dimensionSet(1,-1,-2,0,0,0,0), 0.0)
); // Recoil Pressure




forAll( mesh.C(), celli)
{
    if (alpha1[celli] > 0)
    {
        Marangoni_Constant[celli] = MarangoniPoly.value(T[celli]);

        if (T[celli] <= TL.value())
        {
            pVap[celli] = 0;
        }
        else if (T[celli] > TL.value() && T[celli] <= TH.value())
        {
            //pVap[celli] = RecoilPressurePoly.value(T[celli]); 
            // 100*(R - sqrt(R^2 - (arc_T - T_L).^2));
            if (vap_circle_flag)
            {
                pVap[celli] = 100*(R_vap - Foam::pow(Foam::sqr(R_vap) - Foam::sqr(T[celli] - TL.value()), 0.5));
            }
            else
            {
                pVap[celli] = RecoilPressurePoly.value(T[celli]); 
            }
        }
        else
        {
            scalar my_T_clamped = min(T[celli], Tvap.value()*1.4);
            //pVap[celli] = Rp.value() * p0.value() * Foam::exp(LatentHeatVap.value() * Mm.value() * ((my_T_clamped - Tvap.value()) / (R.value() * my_T_clamped * Tvap.value()))) - p0.value();
            pVap[celli] = f_element_1 * 0.59 * p0.value() * Foam::exp(LatentHeatVap.value() * Mm.value() * ((my_T_clamped - Tvap.value()) / (R.value() * my_T_clamped * Tvap.value())))
            + (1 - f_element_1) * 0.59 * p0.value() * Foam::exp(LatentHeatVap_2.value() * Mm_2.value() * ((my_T_clamped - Tvap_2.value()) / (R.value() * my_T_clamped * Tvap_2.value()))) - p0.value();
        }
    }
    else
    {
        Marangoni_Constant[celli] = 0.0;
        pVap[celli] = 0.0;
    }
    

    const scalar y_coord = mesh.C()[celli].y();

    
    if (y_coord > y_substrate.value())
    {
        if (T[celli] <= Tsolidus1.value())
        {
            // If T <= Tsolidus1, use polycp_m1
            cp[celli] = alpha1[celli] * polycp_m1.value(T[celli]) + (1.0 - alpha1[celli]) * polycp_g.value(T[celli]);
            kappa[celli]=(alpha1[celli]*(polykappa_m1.value(T[celli])))+((1.0-alpha1[celli])*polykappa_g.value(T[celli]));
        }
        else if (T[celli] > Tsolidus1.value() && T[celli] <= Tliquidus1.value())
        {
            // If Tsolidus1 < T <= Tliquidus1, use polycp_m2
            cp[celli] = alpha1[celli] * polycp_m2.value(T[celli]) + (1.0 - alpha1[celli]) * polycp_g.value(T[celli]);
            kappa[celli]=(alpha1[celli]*(polykappa_m2.value(T[celli])))+((1.0-alpha1[celli])*polykappa_g.value(T[celli]));
        }
        else
        {
            // If Tliquidus1 < T, use polycp_m3
            cp[celli] = alpha1[celli] * polycp_m3.value(T[celli]) + (1.0 - alpha1[celli]) * polycp_g.value(T[celli]);
            kappa[celli]=(alpha1[celli]*(polykappa_m3.value(T[celli])))+((1.0-alpha1[celli])*polykappa_g.value(T[celli]));
        }
    }
    else 
    {
        if (T[celli] <= Tsolidus1.value())
        {
            // If T <= Tsolidus1, use polycp_m1
            cp[celli] = alpha1[celli] * polycp_m1.value(T[celli]) + (1.0 - alpha1[celli]) * polycp_g.value(T[celli]);
            //(phi.^4)*(k_m-k_g)+k_g;
            kappa[celli] = polymix.value(alpha1[celli])*(polykappa_powder.value(T[celli])-polykappa_g.value(T[celli])) + polykappa_g.value(T[celli]);
        }
        else if (T[celli] > Tsolidus1.value() && T[celli] <= Tliquidus1.value())
        {
            // If Tsolidus1 < T <= Tliquidus1, use polycp_m2
            cp[celli] = alpha1[celli] * polycp_m2.value(T[celli]) + (1.0 - alpha1[celli]) * polycp_g.value(T[celli]);
            scalar k_s = polymix.value(alpha1[celli])*(polykappa_powder.value(Tsolidus1.value())-polykappa_g.value(Tsolidus1.value())) + polykappa_g.value(Tsolidus1.value());
            scalar k_l = (alpha1[celli]*(polykappa_m3.value(Tliquidus1.value())))+((1.0-alpha1[celli])*polykappa_g.value(Tliquidus1.value()));
            kappa[celli] = ((k_l-k_s)*T[celli]+k_s*Tliquidus1.value()-k_l*Tsolidus1.value())/(Tliquidus1.value()-Tsolidus1.value());
        }
        else
        {
            // If Tliquidus1 < T, use polycp_m3
            cp[celli] = alpha1[celli] * polycp_m3.value(T[celli]) + (1.0 - alpha1[celli]) * polycp_g.value(T[celli]);
            kappa[celli]=(alpha1[celli]*(polykappa_m3.value(T[celli])))+((1.0-alpha1[celli])*polykappa_g.value(T[celli]));
        }
    }


    

}




volScalarField TSolidus
(
    IOobject
    (
        "TSolidus",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("TSolidus",dimensionSet(0, 0, 0, 1, 0),0.0)
);
TSolidus=alpha1*Tsolidus1 + (1.0-alpha1)*Tsolidus2;

volScalarField TLiquidus
(
    IOobject
    (
        "TLiquidus",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("TLiquidus",dimensionSet(0, 0, 0, 1, 0),1.0)
);
TLiquidus=alpha1*Tliquidus1 + (1.0-alpha1)*Tliquidus2;

volScalarField DC
(
    IOobject
    (
        "DC",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("DC",dimensionSet(1,-3,-1,0,0),1.0e14)
);

// volScalarField refineflag
// (
//     IOobject
//     (
//         "refineflag",
//         runTime.timeName(),
//         mesh,
//         IOobject::READ_IF_PRESENT,
//         IOobject::AUTO_WRITE
//     ),
//     mesh,
//     dimensionedScalar("refineflag",dimensionSet(0,0,0,0,0),0.0)
// );

// refineflag=fvc::average(alpha1);

// volScalarField metalaverage
// (
//     IOobject
//     (
//         "metalaverage",
//         runTime.timeName(),
//         mesh,
//         IOobject::READ_IF_PRESENT,
//         IOobject::NO_WRITE
//     ),
//     mesh,
//     dimensionedScalar("metalaverage",dimensionSet(0,0,0,0,0),0.0)
// );
// metalaverage = fvc::average(alpha1);

// volScalarField refineflag2
// (
//     IOobject
//     (
//         "refineflag2",
//         runTime.timeName(),
//         mesh,
//         IOobject::READ_IF_PRESENT,
//         IOobject::AUTO_WRITE
//     ),
//     mesh,
//     dimensionedScalar("refineflag2",dimensionSet(0,0,0,0,0),0.0)
// );
// refineflag2=fvc::average(alpha1);



volScalarField epsilon1
(
    IOobject
    (
        "epsilon1",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("epsilon1",dimensionSet(0,0,0,0,0),0.0)
);

epsilon1=max(min((T-TSolidus)/(TLiquidus-TSolidus),scalar(1)),scalar(0));

volVectorField n_filtered
(
    IOobject
    (
        "n_filtered",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("n_filtered",dimensionSet(0, 0, 0, 0, 0),vector::zero)
);

volScalarField epsilon1mask
(
    IOobject
    (
        "epsilon1mask",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("epsilon1mask",dimensionSet(0,0,0,0,0),0.0)
);

// volScalarField epsilon1mask2
// (
//     IOobject
//     (
//         "epsilon1mask2",
//         runTime.timeName(),
//         mesh,
//         IOobject::READ_IF_PRESENT,
//         IOobject::AUTO_WRITE
//     ),
//     mesh,
//     dimensionedScalar("epsilon1mask2",dimensionSet(0,0,0,0,0),0.0)
// );

// volScalarField e1temp
// (
//     IOobject
//     (
//         "e1temp",
//         runTime.timeName(),
//         mesh,
//         IOobject::READ_IF_PRESENT,
//         IOobject::AUTO_WRITE
//     ),
//     mesh,
//     dimensionedScalar("e1temp",dimensionSet(0,0,0,0,0),0.0)
// );

volVectorField gradT
(
    IOobject
    (
        "gradT",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("gradT",dimensionSet(0, -1, 0, 1, 0),vector::zero)
);

// volVectorField gradAlpha
// (
//     IOobject
//     (
//         "gradAlpha",
//         runTime.timeName(),
//         mesh,
//         IOobject::READ_IF_PRESENT,
//         IOobject::AUTO_WRITE
//     ),
//     mesh,
//     dimensionedVector("gradAlpha",dimensionSet(0, -1, 0, 0, 0),vector::zero)
// );

volScalarField LatentHeat
(
    IOobject
    (
        "LatentHeat",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("LatentHeat",dimensionSet(0, 2, -2, 0, 0),0.0)
);
LatentHeat=alpha1*LatentHeat1 + (1.0-alpha1)*LatentHeat2;

volScalarField xDim
(
    IOobject
    (
        "xDim",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("xDim", dimensionSet(0, 1, 0, 0, 0), 1.0)
);

volScalarField yDim
(
    IOobject
    (
        "yDim",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("yDim", dimensionSet(0, 1, 0, 0, 0), 1.0)
);

volScalarField zDim
(
    IOobject
    (
        "zDim",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zDim", dimensionSet(0, 1, 0, 0, 0), 1.0)
);

// const faceList & ff = mesh.faces();
// const pointField & pp = mesh.points();

// forAll( mesh.C(), celli)
// {
//     // vector XYZ = mesh.C()[celli];
//     // xcoord[celli]=XYZ.x();
//     // zcoord[celli]=XYZ.z();

//     const cell & cc = mesh.cells()[celli];
//     labelList pLabels(cc.labels(ff));
//     pointField pLocal(pLabels.size(), vector::zero);

//     forAll (pLabels, pointi)
//     {
//         pLocal[pointi] = pp[pLabels[pointi]];
//     }

//     // xDim[celli] = Foam::max(pLocal & vector(1,0,0)) - Foam::min(pLocal & vector(1,0,0));
//     yDim[celli] = Foam::max(pLocal & vector(0,1,0)) - Foam::min(pLocal & vector(0,1,0));
//     // zDim[celli] = Foam::max(pLocal & vector(0,0,1)) - Foam::min(pLocal & vector(0,0,1));
// }

// // xDim.correctBoundaryConditions();
// yDim.correctBoundaryConditions();
// // zDim.correctBoundaryConditions();



volScalarField TRHS
(
    IOobject
    (
        "TRHS",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("TRHS",dimensionSet(1, -1, -3, 0, 0),scalar(0.0))
);
//TRHS.write();

volScalarField Tcorr
(
    IOobject
    (
        "Tcorr",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Tcorr",dimensionSet(0, 0, 0, 1, 0),0.0)
);

volScalarField beta
(
    IOobject
    (
        "beta",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("beta",dimensionSet(0, 0, 0, -1, 0),0.0)
);
beta=alpha1*beta1 + (1.0-alpha1)*beta2;

volScalarField rhok
(
    IOobject
    (
        "rhok",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("rhok",dimensionSet(0,0,0,0,0),0.0)
);

volScalarField Num_divU
(
    IOobject
    (
        "Num_divU",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Num_divU",dimensionSet(0,0,-1,0,0),0.0)
);


volVectorField Marangoni
(
    IOobject
    (
        "Marangoni",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("Marangoni",dimensionSet(1, -2, -2, 0, 0),vector::zero)
);





volScalarField Qv
(
    IOobject
    (
        "Qv",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("0", dimensionSet(1,0,-3,0,0,0,0), 0.0)
);// Evaporation Cooling

volScalarField Q_convective
(
    IOobject
    (
        "Q_convective",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("0", dimensionSet(1,0,-3,0,0,0,0), 0.0)
);// convective Cooling

volScalarField Q_radiative
(
    IOobject
    (
        "Q_radiative",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("0", dimensionSet(1,0,-3,0,0,0,0), 0.0)
);// radiative Cooling

// volScalarField ddte1
// (
//     IOobject
//     (
//         "ddte1",
//         runTime.timeName(),
//         mesh,
//         IOobject::NO_READ,
//         IOobject::NO_WRITE
//     ),
//     mesh,
//     dimensionedScalar("ddte1",dimensionSet(0,0,-1,0,0),0.0),
//     zeroGradientFvPatchScalarField::typeName
// );

volScalarField damper
(
    IOobject
    (
        "damper",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("damper",dimless,1.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField thermalDamper
(
    IOobject
    (
        "thermalDamper",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("thermalDamper",dimless,1.0),
    zeroGradientFvPatchScalarField::typeName
);



// volScalarField Ray_Number
// (
//     IOobject
//     (
//         "Ray_Number",
//         runTime.timeName(),
//         mesh,
//         IOobject::NO_READ,
//         IOobject::AUTO_WRITE
//     ),
//     mesh,
//     dimensionedScalar("Ray_Number",dimensionSet(0, 0, 0, -0, 0),-1.0)
// );

volScalarField Deposition
(
    IOobject
    (
        "Deposition",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("Deposition",dimensionSet(1, -1, -3, -0, 0),-1.0)
    // dimensionedScalar("Deposition",dimensionSet(1, 0, -3, -0, 0),-1.0)
);

volScalarField DepositionPrimary
(
    IOobject
    (
        "DepositionPrimary",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("DepositionPrimary",dimensionSet(1, -1, -3, -0, 0),-1.0)
);

volScalarField DepositionReflected
(
    IOobject
    (
        "DepositionReflected",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("DepositionReflected",dimensionSet(1, -1, -3, -0, 0),-1.0)
);

volScalarField Q_attenuated
(
    IOobject
    (
        "Q_attenuated",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Q_attenuated",dimensionSet(1, -1, -3, -0, 0),-1.0)
);

volScalarField Q_interface
(
    IOobject
    (
        "Q_interface",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Q_interface",dimensionSet(1, -1, -3, -0, 0),-1.0)
);


volScalarField Q_interface_liquid
(
    IOobject
    (
        "Q_interface_liquid",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Q_interface_liquid",dimensionSet(1, -1, -3, -0, 0),-1.0)
);

volScalarField Q_interface_powder
(
    IOobject
    (
        "Q_interface_powder",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Q_interface_powder",dimensionSet(1, -1, -3, -0, 0),-1.0)
);

volScalarField Q_Reflected_liquid
(
    IOobject
    (
        "Q_Reflected_liquid",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Q_Reflected_liquid",dimensionSet(1, -1, -3, -0, 0),-1.0)
);

volScalarField Q_Reflected_powder
(
    IOobject
    (
        "Q_Reflected_powder",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Q_Reflected_powder",dimensionSet(1, -1, -3, -0, 0),-1.0)
);

volScalarField Q_Reflected_substrate
(
    IOobject
    (
        "Q_Reflected_substrate",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Q_Reflected_substrate",dimensionSet(1, -1, -3, -0, 0),-1.0)
);

volScalarField Deposition_liquid
(
    IOobject
    (
        "Deposition_liquid",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Deposition_liquid",dimensionSet(1, -1, -3, -0, 0),-1.0)
);

volScalarField Deposition_powder
(
    IOobject
    (
        "Deposition_powder",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("Deposition_powder",dimensionSet(1, -1, -3, -0, 0),-1.0)
);


// volScalarField Ray_Q
// (
//     IOobject
//     (
//         "Ray_Q",
//         runTime.timeName(),
//         mesh,
//         IOobject::READ_IF_PRESENT,
//         IOobject::AUTO_WRITE
//     ),
//     mesh,
//     dimensionedScalar("Ray_Q",dimensionSet(1, 0, -3, 0, 0),scalar(0.0))
// );

// volScalarField Ray_Q_org
// (
//     IOobject
//     (
//         "Ray_Q_org",
//         runTime.timeName(),
//         mesh,
//         IOobject::READ_IF_PRESENT,
//         IOobject::AUTO_WRITE
//     ),
//     mesh,
//     dimensionedScalar("Ray_Q_org",dimensionSet(1, 0, -3, 0, 0),scalar(0.0))
// );

// volScalarField Laser_boundary
// (
//     IOobject
//     (
//         "Laser_boundary",
//         runTime.timeName(),
//         mesh,
//         IOobject::MUST_READ,
//         IOobject::NO_WRITE
//     ),
//     mesh
// );

//Laser_boundary=fvc::average(Laser_boundary);



volScalarField alpha_filtered
(
    IOobject
    (
        "alpha_filtered",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("alpha_filtered",dimensionSet(0, 0, 0, -0, 0),0.0)
);

volScalarField have_melted
(
    IOobject
    (
        "have_melted",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("have_melted",dimensionSet(0, 0, 0, -0, 0),0.0)
);

volScalarField unmelted_powder
(
    IOobject
    (
        "unmelted_powder",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("unmelted_powder",dimensionSet(0, 0, 0, -0, 0),0.0)
);


volScalarField ErrorTrack
(
    IOobject
    (
        "ErrorTrack",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("ErrorTrack",dimensionSet(0, 0, 0, -0, 0),0.0)
);

volScalarField ErrorTrack2
(
    IOobject
    (
        "ErrorTrack2",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("ErrorTrack2",dimensionSet(0, 0, 0, -0, 0),0.0)
);





#include "createAlphaFluxes.H"

// Construct incompressible turbulence model
incompressibleInterPhaseTransportModel turbulence
(
    U,
    phi,
    alphaPhi1,
    mixture
);


#include "createMRF.H"
#include "createFvModels.H"
#include "createFvConstraints.H"


#include "UpdateProps.H"


const faceList & ff = mesh.faces();
const pointField & pp = mesh.points();

forAll( mesh.C(), celli)
{
    // vector XYZ = mesh.C()[celli];
    // xcoord[celli]=XYZ.x();
    // zcoord[celli]=XYZ.z();

    const cell & cc = mesh.cells()[celli];
    labelList pLabels(cc.labels(ff));
    pointField pLocal(pLabels.size(), vector::zero);

    forAll (pLabels, pointi)
    {
        pLocal[pointi] = pp[pLabels[pointi]];
    }

    xDim[celli] = Foam::max(pLocal & vector(1,0,0)) - Foam::min(pLocal & vector(1,0,0));
    yDim[celli] = Foam::max(pLocal & vector(0,1,0)) - Foam::min(pLocal & vector(0,1,0));
    zDim[celli] = Foam::max(pLocal & vector(0,0,1)) - Foam::min(pLocal & vector(0,0,1));
}

xDim.correctBoundaryConditions();
yDim.correctBoundaryConditions();
zDim.correctBoundaryConditions();

scalar yDim_min = gMin(yDim); 

