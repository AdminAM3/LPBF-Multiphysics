


// 读取一些laser参数
label N_sub_divisions(readLabel(LaserProperties.lookup("N_sub_divisions")));

const scalar HS_a(readScalar(LaserProperties.lookup("HS_a")));
const scalar HS_bg(readScalar(LaserProperties.lookup("HS_bg")));
const scalar HS_velocity(readScalar(LaserProperties.lookup("HS_velocity")));
const scalar HS_lg(readScalar(LaserProperties.lookup("HS_lg")));
const scalar HS_Q(readScalar(LaserProperties.lookup("HS_Q"))); 
// HS_Q 可理解为激光总功率，或者最大功率（需结合下文归一化处理）
const vector V_incident(LaserProperties.lookup("V_incident"));

const scalar Radius_Flavour(LaserProperties.lookupOrDefault<scalar>("Radius_Flavour", 2.0));
const Switch debug(LaserProperties.lookupOrDefault<Switch>("", false));
const Switch useLocalSearch
(
    LaserProperties.lookupOrDefault<Switch>("useLocalSearch", true)
);
const Switch PowderSim(LaserProperties.lookupOrDefault<Switch>("PowderSim", false));

const scalar laserStopTime(LaserProperties.lookupOrDefault<scalar>("laserStopTime", GREAT));
// 当 time > laserStopTime 时，激光关闭

const vector xyzMin(LaserProperties.lookup("xyzMin"));
const vector xyzMax(LaserProperties.lookup("xyzMax"));
// const scalar TopMeshXDim(LaserProperties.lookupOrDefault<scalar>("TopMeshXDim", 2.0e-5));
const scalar TopMeshYDim(LaserProperties.lookupOrDefault<scalar>("TopMeshYDim", 2.0e-5));
// const scalar TopMeshZDim(LaserProperties.lookupOrDefault<scalar>("TopMeshZDim", 2.0e-5));
const scalar Qmin(LaserProperties.lookupOrDefault<scalar>("Qmin", 1.0e-6));
// 能量阈值，如果某条光线低于该值就停止追踪
const scalar maxReflectionCount(LaserProperties.lookupOrDefault<scalar>("maxReflectionCount", 5.0));

// 读取abs
List<scalar> absorptivityCoeffs0_30
(
    Foam::List<scalar>(LaserProperties.lookup("absorptivityCoeffs0_30"))
);
List<scalar> absorptivityCoeffs30_75
(
    Foam::List<scalar>(LaserProperties.lookup("absorptivityCoeffs30_75"))
);
List<scalar> absorptivityCoeffs75_90
(
    Foam::List<scalar>(LaserProperties.lookup("absorptivityCoeffs75_90"))
);

const scalar abs_solid_enhance(LaserProperties.lookupOrDefault<scalar>("abs_solid_enhance", 1.2));
const scalar abs_powder_enhance(LaserProperties.lookupOrDefault<scalar>("abs_powder_enhance", 1.2));
// 基于温度和入射角的吸收率增强系数
const Switch T_enhance_flag(LaserProperties.lookupOrDefault<Switch>("T_enhance_flag", false));
const scalar T_max_abs_enhance(LaserProperties.lookupOrDefault<scalar>("T_max_abs_enhance", 3000.0));

List<scalar> abs_T_enhance_Coeffs
(
    Foam::List<scalar>(LaserProperties.lookup("abs_T_enhance_Coeffs"))
);

// 基于 Rayleigh length 的激光初始化
const Switch below_focal_plane(LaserProperties.lookupOrDefault<Switch>("below_focal_plane", true));
const scalar y_init_max(LaserProperties.lookupOrDefault<scalar>("y_init_max", 1.525e-4));
const scalar laser_radius_focal(LaserProperties.lookupOrDefault<scalar>("laser_radius_focal", 2.8e-5));
const scalar wavelength(LaserProperties.lookupOrDefault<scalar>("wavelength", 1.07e-6));
const scalar beam_quality(LaserProperties.lookupOrDefault<scalar>("beam_quality", 1.0));

// 基于光路的吸收率削弱
const Switch attenuation_flag(LaserProperties.lookupOrDefault<Switch>("attenuation_flag", true));
const scalar pVap_total_max(LaserProperties.lookupOrDefault<scalar>("pVap_total_max", 1.5e-8));
const scalar upperLimit_attenu(LaserProperties.lookupOrDefault<scalar>("upperLimit_attenu", 309.5913));
const scalar additional_plume_height(LaserProperties.lookupOrDefault<scalar>("additional_plume_height", 0.001));
const scalar u_max_plume(LaserProperties.lookupOrDefault<scalar>("u_max_plume", 1.5));

// 基于散射的光斑模糊 
const Switch scattering_flag(LaserProperties.lookupOrDefault<Switch>("scattering_flag", true));
const scalar blurring_ratio_max(LaserProperties.lookupOrDefault<scalar>("blurring_ratio_max", 0.4));

// 延迟plume效应
const Switch delayedAttenuation_flag(LaserProperties.lookupOrDefault<Switch>("delayedAttenuation_flag", false));

const scalar t_window_start(LaserProperties.lookupOrDefault<scalar>("t_window_start", 2e-5));
const scalar t_window_end(LaserProperties.lookupOrDefault<scalar>("t_window_end", 1e-5));

scalar pVap_total = pVap_total_last_step;


if (delayedAttenuation_flag)
{
    scalar weightedSum = 0.0;
    scalar totalTime = 0.0;
    scalar timeCovered = 0.0;
    scalar pVap_total_delayed = pVap_total_last_step;

    for (label i = pVap_total_history.size(); i-- > 0;)
    {
        scalar histTime = pVap_total_history[i].second();
        scalar histValue = pVap_total_history[i].first();

        timeCovered += histTime;

        if (timeCovered < t_window_start && timeCovered > t_window_end)
        {
            weightedSum += histValue * histTime;
            totalTime += histTime;
        }

        if (timeCovered >= t_window_start)
        {
            break;
        }
    }

    if (totalTime > SMALL)
    {
        pVap_total_delayed = weightedSum / totalTime;
    }

    pVap_total = pVap_total_delayed;
}





 

// 3) 清空上一时刻的场
Deposition *= 0.0;
DepositionPrimary *= 0.0;
DepositionReflected *= 0.0;
//Ray_Q *= 0.0;

Q_interface *= 0.0;


Q_interface_liquid *= 0.0;
Q_interface_powder *= 0.0;

Q_Reflected_liquid *= 0.0;
Q_Reflected_powder *= 0.0;
Q_Reflected_substrate *= 0.0;

Deposition_liquid *= 0.0;
Deposition_powder *= 0.0;

Q_attenuated *= 0.0;
scalar keyhole_depth = 0.0;


// 4) 初始化一些辅助量
const dimensionedScalar pi = constant::mathematical::pi;
const dimensionedScalar bg_effective("bg_effective",dimensionSet(0, 1, 0, 0, 0),HS_bg);
const dimensionedScalar lg_0("lg_0",dimensionSet(0, 1, 0, 0, 0),HS_lg);
const dimensionedScalar v_laser("v_laser",dimensionSet(0, 1, -1, 0, 0),HS_velocity);
const dimensionedScalar time("time",dimensionSet(0, 0, 1, 0, 0),runTime.time().value());

const point DUMMY_MAX_POINT(-GREAT, -GREAT, -GREAT);
const scalar DUMMY_MIN_SCALAR(-GREAT);

scalar Rayleigh_length = pi.value() * Foam::sqr(laser_radius_focal) / (Foam::sqr(beam_quality) * wavelength); 


scalar y_focal_plane = y_substrate.value() + Rayleigh_length * Foam::pow(Foam::sqr(HS_a / laser_radius_focal) - 1.0, 0.5) * (below_focal_plane ? -1.0 : 1.0);

scalar path_corr = additional_plume_height - min(HS_velocity/u_max_plume,1) * (additional_plume_height + y_substrate.value() - y_init_last);

// 判断是否已经超过激光关闭时间
if (time.value() <= laserStopTime)

{
    // 5) 生成初始光线 - 保留原版高斯方式
    //    首先找到 potential cells 并做 N_sub_divisions
    DynamicList<point> initial_points;
    initial_points.clear();
    DynamicList<label> initialRayCellIDs;
    initialRayCellIDs.clear();

    // dimensionedScalar bg_effective = HS_bg;
    dimensionedScalar lg_effective = lg_0.value() + v_laser.value() * time.value();


    scalar y_init = y_init_max;
    // 遍历网格中心，确认落在激光区域
    forAll(mesh.C(), celli)
    {
        // 仅示例：判断 x,z 是否落在扩大的(1.5 * beam_radius)半径范围
        const scalar xcoord = mesh.C()[celli].x();
        const scalar ycoord = mesh.C()[celli].y();
        const scalar zcoord = mesh.C()[celli].z();

        
        

        if
        ((Foam::sqr(xcoord - bg_effective.value()) < Foam::sqr(2*HS_a))
        && (Foam::sqr(zcoord - lg_effective.value()) < Foam::sqr(2*HS_a)))
        {

            if (ycoord < (y_init + 2 * yDim_min)
                && (alpha_filtered[celli] >= 0.5))
            {
                y_init = ycoord - 2 * yDim_min;
            }
            
            if (Foam::sqr(ycoord - y_init_last) < Foam::sqr(0.75*yDim_min))
            {
                // 对 cell 做 N_sub_divisions
                Info << "cell found " << ycoord << endl;
                for(label iDiv = 0; iDiv < N_sub_divisions; iDiv++)
                {
                    for(label jDiv = 0; jDiv < N_sub_divisions; jDiv++)
                    {
                        point subP
                        (
                            xcoord - 0.5*xDim[celli] + (xDim[celli]/N_sub_divisions)*(iDiv + 0.5),
                            ycoord, // 激光从上打
                            zcoord - 0.5*zDim[celli] + (zDim[celli]/N_sub_divisions)*(jDiv + 0.5)
                        );
                        if
                        (Foam::sqr(subP[0] - bg_effective.value()) + 
                        Foam::sqr(subP[2] - lg_effective.value())
                        <= Foam::sqr(1.5*HS_a))
                        {
                            Info << "subP found " << subP << endl;
                            initial_points.append(subP);
                            initialRayCellIDs.append(celli);
                        }
                    }
                }
            }
            
            
        }
    }
    y_init_last = y_init;


    // 将所有初始光线点收集到一个全局 pointField
    List< pointField > gatheredPoints(Pstream::nProcs());
    gatheredPoints[Pstream::myProcNo()] = pointField(initial_points);
    Pstream::gatherList(gatheredPoints);
    Pstream::scatterList(gatheredPoints);
    // Combine gathered points into one global pointField
    pointField allPoints = ListListOps::combine<Field<vector> >(gatheredPoints, accessOp<Field<vector> >());

    List< List<label> > gatheredCellIDs(Pstream::nProcs());
    gatheredCellIDs[Pstream::myProcNo()] = initialRayCellIDs;
    Pstream::gatherList(gatheredCellIDs);
    Pstream::scatterList(gatheredCellIDs);
    List<label> rayCellIDs = ListListOps::combine<List<label> >(gatheredCellIDs, accessOp<List<label> >());

    // Check if any initial ray points have been generated globally.
    if (allPoints.size() == 0)
    {
         FatalErrorInFunction
             << "No initial ray points were generated. Please check the input parameters."
             << abort(FatalError);
    }




    scalar blurred_ratio = 1.0;
    if (scattering_flag)
    {
        blurred_ratio = 1.0 + blurring_ratio_max * min(pVap_total / pVap_total_max, 1.0) * (1 - min(HS_velocity/u_max_plume,1));
    }



    // const scalar inputPowerRatio = totalWeight / HS_Q;
    // Info << "input power ratio is " << inputPowerRatio << endl;

    // 7) 定义获取吸收率的简化函数(多项式拟合+区分液体/固体)
    auto getAbsorptivity = [&](const scalar DCVal, const scalar isPowder, const scalar angleRad, const scalar T)
    {
        // 根据条件选择对应的系数列表
        const List<scalar>& coeffs = 
            (angleRad <= 0.5236) ? absorptivityCoeffs0_30 :
            (angleRad > 1.3090) ? absorptivityCoeffs75_90 : absorptivityCoeffs30_75;

        scalar sumVal = 0.0;
        scalar thetaPow = 1.0;
        forAll(coeffs, cI)
        {
            sumVal += coeffs[cI] * thetaPow;
            thetaPow *= angleRad; 
        }

        if (isPowder > 0.0)
        {
            // powder
            sumVal *= abs_powder_enhance;
        }
        else if (DCVal >= 100.0)
        {
            // substrate
            sumVal *= abs_solid_enhance;
        }

        if (T_enhance_flag)
        {
            // 二元多项式变量 
            scalar x = min(T, T_max_abs_enhance);
            scalar y = angleRad;

            const List<scalar>& coeffs_T_th = abs_T_enhance_Coeffs;

            if (coeffs_T_th.size() == 21)
            {
                scalar polyVal = 0.0;

                // 手动展开多项式
                polyVal += coeffs_T_th[0];                                      // p00
                polyVal += coeffs_T_th[1] * x;                                  // p10
                polyVal += coeffs_T_th[2] * y;                                  // p01
                polyVal += coeffs_T_th[3] * x * x;                              // p20
                polyVal += coeffs_T_th[4] * x * y;                              // p11
                polyVal += coeffs_T_th[5] * y * y;                              // p02
                polyVal += coeffs_T_th[6] * x * x * x;                          // p30
                polyVal += coeffs_T_th[7] * x * x * y;                          // p21
                polyVal += coeffs_T_th[8] * x * y * y;                          // p12
                polyVal += coeffs_T_th[9] * y * y * y;                          // p03
                polyVal += coeffs_T_th[10] * pow(x, 4);                         // p40
                polyVal += coeffs_T_th[11] * pow(x, 3) * y;                     // p31
                polyVal += coeffs_T_th[12] * x * x * y * y;                     // p22
                polyVal += coeffs_T_th[13] * x * y * y * y;                     // p13
                polyVal += coeffs_T_th[14] * pow(y, 4);                         // p04
                polyVal += coeffs_T_th[15] * pow(x, 5);                         // p50
                polyVal += coeffs_T_th[16] * pow(x, 4) * y;                     // p41
                polyVal += coeffs_T_th[17] * pow(x, 3) * y * y;                 // p32
                polyVal += coeffs_T_th[18] * x * x * y * y * y;                 // p23
                polyVal += coeffs_T_th[19] * x * pow(y, 4);                     // p14
                polyVal += coeffs_T_th[20] * pow(y, 5);                         // p05

                sumVal *= polyVal;
            }
            else
            {
                FatalErrorInFunction
                    << "abs_T_enhance_coeffs size is not 21, but " << coeffs_T_th.size()
                    << exit(FatalError);
            }
        }

        // 限制吸收率在 [0,1] 范围内
        // 最后要确保在 [0,1] 区间
        if (sumVal < 0.0) sumVal = 0.0;
        if (sumVal > 1.0) sumVal = 1.0;
        return sumVal;
    };

    // 8) 追踪光线
    // 为简化存储，这里只用一个循环，不再保留过多 beamDirectionChangePoints 的存储
    // 注意 reflectionCount、初次吸收标记等


    scalar stepSize = 0.25 * yDim_min; 
    

    forAll(allPoints, iRay)
    {
        // 初始位置 & 方向
        point tip = allPoints[iRay];
        scalar ray_path_length = 0.0;
        scalar reflectCount_previous = 0;
        vector dir = V_incident/mag(V_incident); // 归一化

        // reflection 计数
        scalar reflectCount = 0;
        // 初始化Q
        scalar Q = 1.0;

        
        
        // 跟踪当前处理器ID
        label tipProcID = -1;

        while (Q > Qmin && reflectCount <= maxReflectionCount)
        {
            label myCellId = -1;
            // 确定光线尖端所在处理器
            if (tipProcID == Pstream::myProcNo() || tipProcID == -1)
            {
                if (useLocalSearch)
                {
                    myCellId = findLocalCell(tip, rayCellIDs[iRay], mesh, TopMeshYDim, xyzMin, xyzMax); //findLocalCell(tip, rayCellIDs[iRay], mesh, maxLocalSearch, debug);
                }
                else
                {
                    myCellId = mesh.findCell(tip);
                }
            }
                


            // 同步处理器ID
            if (myCellId != -1)
            {
                tipProcID = Pstream::myProcNo();
            }
            else
            {
                tipProcID = -1;
            }
            reduce(tipProcID, maxOp<label>());

            // 同步单元ID和Q值
            label globalCellId = myCellId;
            reduce(globalCellId, maxOp<label>());
            // scalar globalQ = Q;
            // reduce(globalQ, maxOp<scalar>());

            if (globalCellId  < 0)
            {
                // 出界或没找到 -> 光线退出
                if (!(reflectCount>0))
                {
                    Info << "myCellId not found " << tip << endl;
                    Info << "reflectCount is " << reflectCount << endl;
                    Info << "Q is " << Q << endl;
                }

                break;
            }


            if (tipProcID == Pstream::myProcNo())
            {
                //Info << "deal with " << myCellId << "Q is" << Q << "last cell is" << rayCellIDs[iRay] << endl;
                //Ray_Q[myCellId] += Q;
                // if (!(reflectCount>0))
                // {
                //     Ray_Q_org[myCellId] += Q;
                // }
                
                // 拿到局部介质信息(如 n_filtered[myCellId], alpha_filtered[myCellId], DC[myCellId] 等)
                // 以下仅示例:
                vector nHat = n_filtered[myCellId];
                scalar alphaVal = alpha_filtered[myCellId];
                scalar DCVal = DC[myCellId]; 
                scalar isPowder = unmelted_powder[myCellId]; 
                scalar cellArea = xDim[myCellId] * zDim[myCellId];
                if (mag(nHat)>0.5&&alphaVal > 0.5) // 判断是否有材料(阈值可调)
                {
                    
                    if (!(reflectCount>0))
                    {
                        if (tip.y() > (y_substrate.value() + keyhole_depth))
                        {
                            keyhole_depth = tip.y() - y_substrate.value();
                        }
                        
                        // 距离 beam center 计算 Q
                        // 以 mid 点为中心
                        point mid(bg_effective.value(), tip.y(), 
                        lg_effective.value());

                        scalar dist = mag(tip - mid);
                        // convert dist and HS_a to mm
                        scalar dist_mm = dist * 1.0e3;
                        

                        scalar my_y = tip.y() - y_focal_plane;

                        
                        scalar radius_tip_mm = laser_radius_focal * Foam::pow(1.0 + Foam::sqr(my_y / Rayleigh_length), 0.5) * blurred_ratio * 1.0e3;

                        scalar pointPower = (Radius_Flavour * HS_Q / (pi.value()*Foam::sqr(radius_tip_mm))) 
                            * Foam::exp(-Radius_Flavour*Foam::sqr(dist_mm/radius_tip_mm)) * cellArea * 1.0e6;

                        //totalWeight += rayPower[iRay];
                        Q = pointPower; //inputPowerRatio;
                    }
                    
                    // 计算入射角
                    scalar arg = (dir & nHat)/(mag(dir)*mag(nHat));
                    // 修正可能超出 [-1,1]
                    arg = Foam::max(Foam::min(arg, scalar(1.0)), scalar(-1.0));
                    scalar theta = std::acos(arg);

                    // 计算吸收率(简化或多项式)
                    scalar absorptivity = getAbsorptivity(DCVal, isPowder, theta, T[myCellId]);
                    scalar attenuated_ratio = 0.0;
                    
                    if (attenuation_flag)
                    {
                        // 计算光路修正
                        scalar attenu = upperLimit_attenu * min(pVap_total / pVap_total_max, 1.0);
                        if (!(reflectCount>0))
                        {
                            attenuated_ratio = 1.0 - Foam::exp(-attenu * (ray_path_length + path_corr));
                        }
                        else
                        {
                            attenuated_ratio = 1.0 - Foam::exp(-attenu * ray_path_length);
                        }
                        
                    }

                    scalar Power_thisCell = Q / mesh.V()[myCellId];
                    scalar Power_thisCell_corrected = Power_thisCell / Energy_Correction;
                    // 区分第一次或反射后吸收
                    if (!(reflectCount>0))
                    {
                        // 第一次吸收：累积当前 Q 到 totalEnergy，并更新初始吸收沉积
                        
                        Q_interface[myCellId] += Power_thisCell;
                        DepositionPrimary[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio);
                        Q_attenuated[myCellId] += absorptivity*attenuated_ratio*Power_thisCell_corrected;

                        if (DCVal < 100.0)
                        {
                            Q_interface_liquid[myCellId] += Power_thisCell_corrected;
                            Deposition_liquid[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio);
                        }
                        else if (isPowder > 0.0)
                        {
                            Q_interface_powder[myCellId] += Power_thisCell_corrected;
                            Deposition_powder[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio);
                        }
                        
                        
                    }
                    else
                    {
                        // 反射后吸收
                        DepositionReflected[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio);
                        Q_attenuated[myCellId] += absorptivity*attenuated_ratio*Power_thisCell_corrected;
                        if (DCVal < 100.0)
                        {
                            Q_Reflected_liquid[myCellId] += Power_thisCell_corrected;
                            Deposition_liquid[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio);
                        }
                        else if (isPowder > 0.0)
                        {
                            Q_Reflected_powder[myCellId] += Power_thisCell_corrected;
                            Deposition_powder[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio);
                        }
                        else
                        {
                            Q_Reflected_substrate[myCellId] += Power_thisCell_corrected;
                        }
                        
                    }
                    Deposition[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio); //DepositionPrimary[myCellId] + DepositionReflected[myCellId];
                
                    Q *= (1.0 - absorptivity) * (1 - attenuated_ratio);

                    // 若入射角大于90度(近乎切线) 可以让光线折返或视作失效
                    if (theta > pi.value()/2.0)
                    {
                        // 设剩余能量清零，退出
                        Q = 0.0;
                        Info << "incident angle larger than 90 " << tip << dir <<endl;
                    }
                    else
                    {
                        // 反射
                        reflectCount++;
                        // 简单镜面反射公式：dir' = dir - 2(dir·n)n/|n|^2
                        dir = dir - 2.0*((dir & nHat)/(magSqr(nHat)))*nHat;
                    }
                }
                else if (alphaVal>0.5&&mag(nHat)<0.5)
                {
                    if (!(reflectCount>0))
                    {
                        if (tip.y() > (y_substrate.value() + keyhole_depth))
                        {
                            keyhole_depth = tip.y() - y_substrate.value();
                        }
                        
                        // 距离 beam center 计算 Q
                        // 以 mid 点为中心
                        point mid(bg_effective.value(), tip.y(), 
                        lg_effective.value());

                        scalar dist = mag(tip - mid);
                        // convert dist and HS_a to mm
                        scalar dist_mm = dist * 1.0e3;
                        

                        scalar my_y = tip.y() - y_focal_plane;

                        
                        scalar radius_tip_mm = laser_radius_focal * Foam::pow(1.0 + Foam::sqr(my_y / Rayleigh_length), 0.5) * blurred_ratio * 1.0e3;

                        scalar pointPower = (Radius_Flavour * HS_Q / (pi.value()*Foam::sqr(radius_tip_mm))) 
                            * Foam::exp(-Radius_Flavour*Foam::sqr(dist_mm/radius_tip_mm)) * cellArea * 1.0e6;

                        //totalWeight += rayPower[iRay];
                        Q = pointPower; //inputPowerRatio;
                    }
                    
                    scalar absorptivity = getAbsorptivity(DCVal, isPowder, 0, T[myCellId]);
                    scalar attenuated_ratio = 0.0;

                    if (attenuation_flag)
                    {
                        // 计算光路修正
                        scalar attenu = upperLimit_attenu * min(pVap_total / pVap_total_max, 1.0);
                        if (!(reflectCount>0))
                        {
                            attenuated_ratio = 1.0 - Foam::exp(-attenu * (ray_path_length + path_corr));
                        }
                        else
                        {
                            attenuated_ratio = 1.0 - Foam::exp(-attenu * ray_path_length);
                        }
                        
                    }

                    scalar Power_thisCell = Q / mesh.V()[myCellId];
                    scalar Power_thisCell_corrected = Power_thisCell / Energy_Correction;
                    // 区分第一次或反射后吸收
                    if (!(reflectCount>0))
                    {
                        // 第一次吸收：累积当前 Q 到 totalEnergy，并更新初始吸收沉积
                        
                        Q_interface[myCellId] += Power_thisCell;
                        DepositionPrimary[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio);
                        Q_attenuated[myCellId] += absorptivity*attenuated_ratio*Power_thisCell_corrected;
                        
                        if (DCVal < 100.0)
                        {
                            Q_interface_liquid[myCellId] += Power_thisCell_corrected;
                            Deposition_liquid[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio);
                        }
                        else if (isPowder > 0.0)
                        {
                            Q_interface_powder[myCellId] += Power_thisCell_corrected;
                            Deposition_powder[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio);
                        }
                        

                    }
                    else
                    {
                        // 反射后吸收
                        DepositionReflected[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio);
                        Q_attenuated[myCellId] += absorptivity*attenuated_ratio*Power_thisCell_corrected;
                        if (DCVal < 100.0)
                        {
                            Q_Reflected_liquid[myCellId] += Power_thisCell_corrected;
                            Deposition_liquid[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio);
                        }
                        else if (isPowder > 0.0)
                        {
                            Q_Reflected_powder[myCellId] += Power_thisCell_corrected;
                            Deposition_powder[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio);
                        }
                        else
                        {
                            Q_Reflected_substrate[myCellId] += Power_thisCell_corrected;
                        }
                        
                    }
                    Deposition[myCellId] += absorptivity*Power_thisCell_corrected*(1-attenuated_ratio); //DepositionPrimary[myCellId] + DepositionReflected[myCellId];DepositionReflected[myCellId];

                    Q *= (1.0 - absorptivity) * (1 - attenuated_ratio);

                    dir = -dir;
                    reflectCount++;
                    Info << "skipped interface " << tip << dir <<endl;
                }
                
                
                
            }
            else
            {
                dir = DUMMY_MAX_POINT;
                Q = DUMMY_MIN_SCALAR;
                //tip = DUMMY_MAX_POINT;
                ray_path_length = DUMMY_MIN_SCALAR;
            }
            rayCellIDs[iRay] = globalCellId;
            reduce(dir, maxOp<vector>());
            //Info << "reduced dir " << endl;

            reduce(reflectCount, maxOp<scalar>());
            reduce(keyhole_depth, maxOp<scalar>());

            reduce(Q, maxOp<scalar>());
            //Info << "reduced Q " << endl;
            // 更新 tip
            tip += stepSize * dir; 

            if (reflectCount > reflectCount_previous)
            {
                ray_path_length = stepSize;
                reflectCount_previous = reflectCount;
            }
            else
            {
                ray_path_length += stepSize;
            }

            reduce(reflectCount_previous, maxOp<scalar>());

            // 测试新tip
            if (tipProcID == Pstream::myProcNo())
            {
                
                label myCellId_next = findLocalCell(tip, rayCellIDs[iRay], mesh, TopMeshYDim, xyzMin, xyzMax);
                while (myCellId_next == myCellId)
                {
                    tip += stepSize * dir;
                    ray_path_length += stepSize;
                    myCellId_next = findLocalCell(tip, rayCellIDs[iRay], mesh, TopMeshYDim, xyzMin, xyzMax);
                }
                // if (myCellId_next < 0)
                // {
                //     V1_tip = DUMMY_MAX_POINT;
                // }
                // else
                // {
                //     V1_tip = tip;
                // }
                myCellId = myCellId_next;
                
            }
            else
            {
                tip = DUMMY_MAX_POINT;
                ray_path_length = DUMMY_MIN_SCALAR;
            }

            globalCellId = myCellId;
            reduce(globalCellId, maxOp<label>());
            rayCellIDs[iRay] = globalCellId;

            if (myCellId < 0)
            {
                tipProcID = -1;
            }

            reduce(tipProcID, maxOp<label>());
            reduce(tip, maxOp<vector>());
            reduce(ray_path_length, maxOp<scalar>());

        } // end while
    } // end forAll rays

    // 统计并输出接口能量比例：每束光第一次吸收时的能量总和除以 HS_Q
    // Q_interface = fvc::average(Q_interface);
    // Q_interface.correctBoundaryConditions();
    const scalar Q_interface_total = fvc::domainIntegrate(Q_interface).value();
    const scalar corrected_energy_ratio = Q_interface_total / Energy_Correction / HS_Q;
    Info << "inputEnergyRatio at Interface is " << corrected_energy_ratio << endl;
    Energy_Correction = Q_interface_total / HS_Q;
    Info << "Energy Correction Ratio for Next Step is " << Energy_Correction << endl;


    

    const scalar Q_interface_liquid_total = fvc::domainIntegrate(Q_interface_liquid).value();
    const scalar Q_interface_powder_total = fvc::domainIntegrate(Q_interface_powder).value();
    Info << "Q_interface_liquid_total is " << Q_interface_liquid_total << endl;
    Info << "Q_interface_powder_total is " << Q_interface_powder_total << endl;
    const scalar Q_Reflected_liquid_total = fvc::domainIntegrate(Q_Reflected_liquid).value();
    const scalar Q_Reflected_powder_total = fvc::domainIntegrate(Q_Reflected_powder).value();
    const scalar Q_Reflected_substrate_total = fvc::domainIntegrate(Q_Reflected_substrate).value();
    Info << "Q_Reflected_liquid_total is " << Q_Reflected_liquid_total << endl;
    Info << "Q_Reflected_powder_total is " << Q_Reflected_powder_total << endl;
    Info << "Q_Reflected_substrate_total is " << Q_Reflected_substrate_total << endl;
    const scalar Deposition_liquid_total = fvc::domainIntegrate(Deposition_liquid).value();
    const scalar Deposition_powder_total = fvc::domainIntegrate(Deposition_powder).value();
    Info << "Deposition_liquid_total is " << Deposition_liquid_total << endl;
    Info << "Deposition_powder_total is " << Deposition_powder_total << endl;
    // DepositionPrimary = fvc::average(DepositionPrimary);
    // DepositionPrimary.correctBoundaryConditions();
    // DepositionReflected = fvc::average(DepositionReflected);
    // DepositionReflected.correctBoundaryConditions();
    const scalar DepositionPrimary_Integrated = fvc::domainIntegrate(DepositionPrimary).value();
    const scalar DepositionReflected_Integrated = fvc::domainIntegrate(DepositionReflected).value();
    
    const scalar DepositionPrimary_Ratio = DepositionPrimary_Integrated / HS_Q;
    Info << "DepositionPrimary_Ratio is " << DepositionPrimary_Ratio << endl;
    const scalar DepositionReflected_Ratio = DepositionReflected_Integrated / HS_Q;
    Info << "DepositionReflected_Ratio is " << DepositionReflected_Ratio << endl;

    const scalar Q_attenuated_total = fvc::domainIntegrate(Q_attenuated).value();
    Info << "Q_attenuated_total is " << Q_attenuated_total << endl;

    pVap_total_last_step = fvc::domainIntegrate(pVap).value();
    Info << "pVap_total is " << pVap_total_last_step << endl;



    pVap_total_history.append(Tuple2<scalar, scalar>(pVap_total_last_step, runTime.deltaTValue()));

    // Remove old entries beyond the averaging window:
    scalar pVap_dt_accumulated = 0.0;
    List<Tuple2<scalar, scalar>> pVap_total_history_new; // 新列表，用于存储较新的数据
    if (pVap_total_history.size() > 0)
    {
        for (label i = pVap_total_history.size() - 1; i >= 0; i--)
        {
            pVap_dt_accumulated += pVap_total_history[i].second();
            if (pVap_dt_accumulated > t_window_start)
            {
                // 从 i+1 开始，复制到末尾
                for (label j = i+1; j < pVap_total_history.size(); j++)
                {
                    pVap_total_history_new.append(pVap_total_history[j]);
                }
                break; // 只处理一次
            }
        }
    }
    

    // 如果没有触发时间窗口限制，则保留所有数据
    if (pVap_total_history_new.size() == 0)
    {
        pVap_total_history_new = pVap_total_history;
    }

    // 更新 pVap_total_history，使其仅包含较新的数据
    pVap_total_history = pVap_total_history_new;



    Info << "keyhole_depth is " << keyhole_depth << endl;

    // 统计本时间步总能量沉积
    scalar totalQDeposited = fvc::domainIntegrate(Deposition).value();
    
    // 主处理器输出统计信息

    Info << "Total Q deposited at time " << time.value() 
    << ": " << totalQDeposited << endl;

    

}
// 暂不需要需要输出光线轨迹

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
