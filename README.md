# Battery Thermal Phase 1

2D single-cell heat conduction in OpenFOAM using `laplacianFoam`.

## Cases

| Case        | Current | Heat source | Duration | Initial T | Final T  |
|-------------|--------:|------------:|---------:|----------:|---------:|
| 1C physical | 7 A     | 0.00304 K/s | 3600 s   | 298.15 K  | 309.10 K |
| 3C physical | 21 A    | 0.02738 K/s | 1200 s   | 298.15 K  | 331.01 K |

## Cell

- Rectangular 7 Ah cell from Huo et al.
- Full size: 118 x 63 x 13 mm
- Density: 2500 kg/m3
- Specific heat: 1000 J/kgK
- Thermal conductivity: 3 W/mK
- Thermal diffusivity: 1.2e-6 m2/s

## Assumptions

- Effective internal resistance: 0.015 ohm
- Only irreversible Joule heat is included.
- Entropic heat is neglected because dU/dT data is unavailable.
- The 2D X-Y model does not resolve through-thickness gradients.

## Run

```bash
source /usr/lib/openfoam/openfoam2412/etc/bashrc
cd phase1_2d_1C_physical
blockMesh
checkMesh
laplacianFoam
