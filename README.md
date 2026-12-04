# SILEC – Sistema de Idoneidad Lechera y Climática

Google Earth Engine (JavaScript) code for a dynamic land suitability model to identify potential sites for intensive dairy cattle farms in Mexico.

Suitability S(x, t) is a state variable initialized with a land suitability index (SI) and updated with the equation

dS/dt = k·∇²S + β·f(P_{t−1}, E_t) − γ·C_L(t)

where the Laplacian term represents spatial connectivity, f is the normalized water balance (CHIRPS precipitation of the previous year minus TerraClimate actual evapotranspiration), and C_L is the heat load of dairy cattle derived from the temperature–humidity index (THI). Future conditions (2045, SSP2-4.5) use NEX-GDDP-CMIP6 (MRI-ESM2-0) with the delta method.

## Files

- `silec_investigacion.js` – research version. It contains the model, the user interface, and the batch export tasks used for validation (60 operating dairy farms vs. 200 random points), the one-factor-at-a-time sensitivity analysis (13 variants), and the municipal case studies.
- `silec_app.js` – public version deployed as the SILEC Earth Engine App (`MODO_INVESTIGADORA = false`; no export tasks). It includes CSV and PNG downloads for the selected locality.

## Public application

https://confident-slice-510323-t7.projects.earthengine.app/view/silec

## Requirements

A Google Earth Engine account and a Cloud project registered for Earth Engine. The national vector layers (INEGI, CONANP, CONABIO, CENAPRED) are read as project assets; edit the `CARPETA` variable to point to your own copies.

## Citation

Ramírez-Uranga, K.Q., Sánchez-Cohen, I., Meza-Herrera, C.A., Reyes-Camarillo, F.R., Pérez-Marín, C.C. Dynamic land suitability for intensive dairy cattle farm siting under heat stress: a coupled water–biotic model in Google Earth Engine (manuscript under review).
