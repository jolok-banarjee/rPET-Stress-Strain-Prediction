# rPET-Stress-Strain-Prediction

Datasets, Python analysis notebooks, statistical validation scripts, ASTM D638 CAD files, laboratory photographs, and equipment bill of materials supporting the manuscript:

> **Mechanical performance and interpretable stress prediction of recycled PET bottle filaments for additive manufacturing**  
> *Discover Applied Sciences* (Springer Nature)  
> Department of Aerospace Engineering, Aviation and Aerospace University, Bangladesh (AAUB)

---

## Repository Structure

```text
rPET-Stress-Strain-Prediction/
├── README.md
├── LICENSE
├── requirements.txt
├── .gitignore
├── cad/
│   ├── ASTM_D638_Type_IV.SLDPRT                    # SolidWorks 3D CAD model of tensile specimen
│   ├── ASTM_D638_Type_IV.STL                       # Slicer-ready 3D printable mesh
│   ├── ASTM_D638_Type_IV_Drawing.pdf               # Engineering dimension drawing
│   └── ASTM_D638_Type_IV_Dimensions.jpg            # Specimen dimension reference
├── code/
│   ├── Stress_Strain_Graph_and_Dataset_Create.ipynb  # Raw UTM curve processing & ASTM D638 extraction
│   ├── XGBoost.ipynb                                 # 15-fold specimen-grouped CV, tuning & TreeSHAP
│   └── run_statistical_analysis.py                   # One-way ANOVA, Tukey HSD, eta^2, Kruskal-Wallis
├── data/
│   ├── raw_utm_curves/                             # 15 raw TM2101 UTM Excel exports (ABS, PETG, PLA, rPET-1, rPET-2)
│   ├── Tensile_Test_Full_Data_ALL_SPECIMENS.xlsx     # Processed 15 specimens (15,738 point-wise rows)
│   ├── Feature_Selection_All_Runs.xlsx / .pdf        # Stepwise feature-pruning logs
│   ├── XGBoost_Final_Predictions.xlsx / .csv         # Specimen-grouped stress predictions
│   ├── Statistical_Analysis_Results.xlsx             # Full ANOVA, Tukey HSD & Kruskal-Wallis workbook
│   ├── Statistical_Analysis_Report.md                # Markdown statistical summary
│   └── Equipment_BOM_Summary.csv                     # Machine-readable component cost table
├── docs/
│   ├── Equipment_Cost_Breakdown_and_BOM.pdf          # Print-ready 2-page US Letter BOM & cost breakdown
│   ├── Equipment_BOM_Summary.csv                     # Machine-readable component cost summary
│   ├── Cost Breakdown.pdf                            # Original procurement cost breakdown
│   ├── Purchase List.pdf                             # Itemized hardware purchase invoices summary
│   └── Required components for stepper_Machine Automation.pdf  # Stepper winding electronics list
└── images/
    ├── apparatus_overview.jpg
    ├── benchtop_setup.jpg
    ├── bottle_cutter_washers.jpg
    ├── filament_production_steps.jpg
    ├── pre_assemble_machine.jpg
    ├── fractured_specimens.jpg
    ├── utm_machine_setup.jpg
    ├── utm_software_tm2101.png
    ├── average_stress_strain_curves.png
    ├── Statistical_Comparison_ANOVA_Tukey.png        # Exploratory ANOVA/Tukey/Kruskal-Wallis summary plot
    ├── lab_gallery/                                  # 8 curated hardware, printing & testing photos
    │   ├── apparatus_wiring_and_gears.jpg
    │   ├── ssr_25dd_relay_module.jpg
    │   ├── rpet_dogbone_on_buildplate.jpg
    │   ├── rpet2_green_specimens_closeup.jpg
    │   ├── pla_specimens_with_print_log.jpg
    │   ├── comparative_specimens_rpet_petg_abs_pla.jpg
    │   ├── bambu_petg_material_screen.jpg
    │   └── utm_tensile_fracture_in_grips.jpg
    ├── raw_lab_photos/                               # 47 additional raw fabrication & specimen photos
    └── testing_photos/                               # 13 tensile testing & stress-strain plot captures
```

---

## Key Experimental & Modeling Summary

* **Apparatus Cost (7 December 2026: `1 USD = 124.36 BDT`):** **BDT 13,227 (~USD 106.36)** across mechanical/thermal hardware (`BDT 8,802` / `66.5%`) and stepper-winding electronics (`BDT 4,425` / `33.5%`).
* **Tensile Dataset:** `5` material groups (`ABS`, `PETG`, `PLA`, `rPET-1`, `rPET-2`), `n = 3` replicates per group (`15` physical specimens, `15,738` total stress–strain observations) tested on a `TM2101 V5.74(C)` dual-column UTM at `5 mm/min` per ASTM D638 Type IV.
* **Statistical Validation:** One-way ANOVA (`p ≤ 0.019`, `η² = 0.662–0.901`) and non-parametric Kruskal–Wallis (`p ≤ 0.040`) confirm significant group differences across all seven tensile properties.
* **XGBoost + TreeSHAP:** 15-fold leave-one-specimen-out cross-validation achieves `RMSE = 0.901 ± 0.660 MPa` (`mean R² = 0.9931`).

---

## Reproducibility & Quick Start

1. **Install dependencies:**
   ```bash
   pip install -r requirements.txt
   ```
2. **Run statistical validation (`n = 3` per material, `N = 15` specimens):**
   ```bash
   python code/run_statistical_analysis.py
   ```
3. **Run Jupyter notebooks** (`code/Stress_Strain_Graph_and_Dataset_Create.ipynb` and `code/XGBoost.ipynb`) in JupyterLab / VS Code to reproduce tensile property extraction from `data/raw_utm_curves/`, 15-fold specimen-group cross-validation, hyperparameter tuning, and TreeSHAP attribution.

---

## Corresponding Authors & Contact

- **Jolok Banarjee** — `jolok21014026@aaub.edu.bd` (Department of Aerospace Engineering, AAUB)
- **Shahrukh Khan** — `aero.shahrukh93@bsmraau.edu.bd` (Department of Aerospace Engineering, AAUB)
