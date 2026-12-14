
// cp=(epsilon1*(alpha1*cp1 + (1.0-alpha1)*cp2)) + ((1.0-epsilon1)*(alpha1*cp1solid + (1.0-alpha1)*cp2solid));
// kappa=(epsilon1*(alpha1*kappa1 + (1.0-alpha1)*kappa2)) + ((1.0-epsilon1)*(alpha1*kappa1solid + (1.0-alpha1)*kappa2solid));
TSolidus=alpha1*Tsolidus1 + (1.0-alpha1)*Tsolidus2;
TLiquidus=alpha1*Tliquidus1 + (1.0-alpha1)*Tliquidus2;
// LatentHeat=alpha1*LatentHeat1 + (1.0-alpha1)*LatentHeat2;
beta=alpha1*beta1 + (1.0-alpha1)*beta2;

alpha_filtered=alpha1;
//mySigma = mixture.surfaceTensionForce();

//Info<< "Surface tension range: " << min(mySigma).value() << " ~ " << max(mySigma).value() << endl;

forAll( mesh.C(), celli)
{
    if(alpha1[celli]>0.05)
    {
        TSolidus[celli]=Tsolidus1.value();
        TLiquidus[celli]=Tliquidus1.value();
    }
    
    if(alpha1[celli]>0.99)
    {

        alpha_filtered[celli]=1.0;

    }
    else
    {

        if(alpha1[celli]<0.01)
        {

            alpha_filtered[celli]=0.0;

        }
        else
        {
            alpha_filtered[celli]=alpha1[celli];
        }

    }


    if (alpha_filtered[celli] > 0)
    {
        Marangoni_Constant[celli] = MarangoniPoly.value(T[celli]);

        if (T[celli] <= TL.value())
        {
            pVap[celli] = 0;
        }
        else if (T[celli] > TL.value() && T[celli] < TH.value())
        {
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


    if (DC[celli] < 100.0 && alpha_filtered[celli] >= 0.01)
    {
        have_melted[celli] = 1.0;
    }

    if (y_coord < y_powder_max)
    {
        if (have_melted[celli] < 1.0)
        {
            unmelted_powder[celli] = alpha_filtered[celli];
        }
        else
        {
            unmelted_powder[celli] = 0.0;
        }
    }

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
        if (unmelted_powder[celli] > 0.0)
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
        else
        {
            if (T[celli] <= Tsolidus1.value())
            {
                // If T <= Tsolidus1, use polycp_m1
                cp[celli] = alpha1[celli] * polycp_m1.value(T[celli]) + (1.0 - alpha1[celli]) * polycp_g.value(T[celli]);
                //(phi.^4)*(k_m-k_g)+k_g;
                kappa[celli] = polymix.value(alpha1[celli])*(polykappa_m1.value(T[celli])-polykappa_g.value(T[celli])) + polykappa_g.value(T[celli]);
            }
            else if (T[celli] > Tsolidus1.value() && T[celli] <= Tliquidus1.value())
            {
                // If Tsolidus1 < T <= Tliquidus1, use polycp_m2
                cp[celli] = alpha1[celli] * polycp_m2.value(T[celli]) + (1.0 - alpha1[celli]) * polycp_g.value(T[celli]);
                scalar k_s = polymix.value(alpha1[celli])*(polykappa_m1.value(Tsolidus1.value())-polykappa_g.value(Tsolidus1.value())) + polykappa_g.value(Tsolidus1.value());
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

}


kappa.correctBoundaryConditions();

rhok=(1.0-max(epsilon1*(beta)*(T-TLiquidus),0.0));
rhok.correctBoundaryConditions();



//update the cell size fields

// update the cell size fields










// refineflag=fvc::average(alpha1);
// metalaverage = fvc::average(alpha1);

// refineflag2*=0.0;
// refineflag2+=metalaverage;

// forAll( mesh.C(), celli)
// {
// if((metalaverage[celli]>0.1&&metalaverage[celli]<0.9)||refineflag2[celli]>0.1){
// refineflag2[celli]=0.5;
// }
// }


alpha_filtered.correctBoundaryConditions();

LatentHeat=alpha_filtered*LatentHeat1 + (1.0-alpha_filtered)*LatentHeat2;

volVectorField gradepsilon1(fvc::grad(alpha_filtered));

gradepsilon1.correctBoundaryConditions();

n_filtered = fvc::grad(alpha_filtered)/((mag(gradepsilon1) + deltaN));

n_filtered.correctBoundaryConditions();

// volScalarField 
epsilon1.correctBoundaryConditions();
volScalarField e1temp(fvc::average(epsilon1));

e1temp.correctBoundaryConditions();

forAll( mesh.C(), celli)
{
    if(e1temp[celli]<=0.95)
    {
        epsilon1mask[celli]=0.0;
    }
    else
    {
        epsilon1mask[celli]=epsilon1[celli];
    }

}

epsilon1mask.correctBoundaryConditions();

// volScalarField e2temp(fvc::average(epsilon1mask));
// epsilon1mask2*=0.0;
// forAll( mesh.C(), celli)
// {
//     if(e2temp[celli]<=0.95)
//     {
//         epsilon1mask2[celli]=0.0;
//     }
//     else
//     {
//         epsilon1mask2[celli]=epsilon1mask[celli];
//     }

// }

gh=epsilon1mask*(g & mesh.C());
ghf= fvc::interpolate(epsilon1mask)*(g & mesh.Cf());
