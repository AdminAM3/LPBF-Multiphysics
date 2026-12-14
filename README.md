# High-fidelity multiphysics modeling of laser powder bed fusion

This repository contains research source code accompanying the following publication:

**Jian Yang, Akash Aggarwal, and Christian Leinenbach**  
*High-fidelity multiphysics modeling of laser powder bed fusion: Coupling laser absorption, vaporization, and powder heat transfer.*  
International Journal of Heat and Mass Transfer, **265** (2026), 128801.  
[https://doi.org/10.1016/j.ijheatmasstransfer.2026.128801](https://doi.org/10.1016/j.ijheatmasstransfer.2026.128801)

## Abstract

Laser Powder Bed Fusion (LPBF) involves strongly coupled physical phenomena that are difficult to reproduce and validate. In this work, we develop a high-fidelity multiphysics model within the open-source CFD framework OpenFOAM that overcomes key algorithmic limitations of existing approaches. The model incorporates (i) multi-element vaporization, (ii) temperature- and phase-dependent laser absorptivity, (iii) a computationally efficient treatment of laser attenuation and scattering by the vapor plume, and (iv) an improved powder-bed representation using a non-binary initialization of the Volume of Fluid (VOF) field. This approach avoids artificial interface diffusion and enables accurate prediction of powder–gas free surfaces, thermal conductivity in partially dense regions, laser reflections, and melt pool heat transfer. The model is validated against in-situ synchrotron X-ray imaging and laser absorption measurements for Ti-6Al-4V and SS316L over a wide processing window. The results show that neglecting any of these physical contributions leads to substantial errors in melt pool morphology and absorbed energy. A sensitivity analysis quantifies the influence of individual material and process parameters. Overall, the model bridges critical gaps between simulation and in-situ characterization and provides a predictive and extensible framework for advancing LPBF process understanding.



## Repository contents

|Directory|Description|
|-|-|
|`OpenFoamSolver\_abs\_corr/`|OpenFOAM solver source code, developed from laserbeamFoam, including thermal-fluid dynamics, phase change, laser ray tracing, vaporization and powder-specific physical models.|
|`Powder\_Geo/`|MATLAB scripts for particle size distribution, particle geometry processing and non-binary VOF initialization. Example particle coordinates and radii are provided in `LIGGGHTS/LongPowderBed.csv`.|
|`case2/`|Example Ti-6Al-4V bare-plate laser scanning case, including material properties, initial and boundary conditions, mesh generation dictionaries and numerical settings.|

## Software requirements

* [OpenFOAM 10](https://openfoam.org/version/10/) (OpenFOAM Foundation distribution).
* [swak4Foam](https://sourceforge.net/p/openfoam-extend/swak4Foam/ci/default/tree/) for the `groovyBC` boundary conditions used in the example case. 

MATLAB Powder geometry initialization



The example powder geometry can be processed using `Powder\_Geo/LIGGGHTS/Particles\_plot\_write\_new.m` from the `LIGGGHTS` directory. This generates `FieldsDataPowderBede90\_0526.txt`, which is the input to `f\_vol\_all\_sphere\_contact\_on.m` in the parent directory. Copy the generated input file to that directory before running the second script. The resulting `boxToCell` entries must be incorporated into a suitable OpenFOAM `setFieldsDict` with substrate and gas initialization. The main script assumes a 5 µm Cartesian cell size and 1 µm sampling resolution. The alternative fine-resolution and cube scripts require their own particle input files or adapted filenames and geometry settings.

The supplied CSV serves as example particle geometry for the subsequent initialization steps. The original MATLAB algorithm sums individual particle contributions. overlapping particles may produce volume fractions above unity, which should be checked before use.

## Citation and attribution

If you use this model or its powder geometry methodology in your research, please cite:

Yang, J., Aggarwal, A., \& Leinenbach, C. (2026). High-fidelity multiphysics modeling of laser powder bed fusion: Coupling laser absorption, vaporization, and powder heat transfer. *International Journal of Heat and Mass Transfer, 265*, 128801. https://doi.org/10.1016/j.ijheatmasstransfer.2026.128801

The solver builds upon laserbeamFoam and OpenFOAM. Original source-code copyright and GNU GPL notices are retained in the corresponding files. Third-party dependencies are subject to their respective licenses. 

