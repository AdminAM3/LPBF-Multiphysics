/*--------------------------------*- C++ -*----------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Version:  10
     \\/     M anipulation  |
\*---------------------------------------------------------------------------*/
FoamFile
{
    format      ascii;
    class       dictionary;
    location    "constant";
    object      physicalProperties.water;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

viscosityModel  constant;

nu              2.1545e-07;

rho             4122;

    //cp  790;
    //cpsolid 830;
    //kappa  26.9;
	//kappasolid  33.0; 
	Tsolidus 1878;
	Tliquidus 1933;
    LatentHeat 3.65e5;
    beta    6.05e-5;
    poly_kappa1   (2.77 0.01327 0 0 0 0 0 0);
    poly_kappa2   (-175.5085 0.1082 0 0 0 0 0 0);
    poly_kappa3   (-12.752 0.024 0 0 0 0 0 0);

    poly_cp1   (650 0 0 0 0 0 0 0);
    poly_cp2   (-5530.5 3.291 0 0 0 0 0 0);
    poly_cp3   (831 0 0 0 0 0 0 0); 


// ************************************************************************* //
