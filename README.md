# Automated ACPF Edge-of-Field Bioreactor Siting & Sizing Workflow (HUC12 `070801050404`)

**Author:** Pooja Timilsina (`poojat@iastate.edu`)  
**Date:** December 16, 2026  
**Course:** DABE 4560 / 5560 — Python & GIS Final Project  

---

## 1. Project Overview
This project automates an end-to-end edge-of-field denitrifying bioreactor conservation planning workflow for **HUC12 `070801050404`** (Headwaters Keigley Branch, IA) using Python, `arcpy`, the **Agricultural Conservation Planning Framework (ACPF V7 Pro)**, and a custom Python Toolbox (**`Bioreactor_sizing.pyt`**).

The workflow:
1. Initializes the HUC12 file geodatabase and downloads watershed boundaries, gSSURGO soils, 2019–2024 NASS Cropland Data Layer (CDL) rasters, and US Roads via ACPF utilities (`u1`–`u4`, `u6`).
2. Performs D8 hydro-conditioning (`Fill`, `FlowDir`, `FlowAcc`, `Hillshade`), identifies the main 15,202.8-acre watershed outlet, and delineates stream reaches and catchments.
3. Computes field-level slope statistics and classifies tile-drained agricultural fields.
4. Identifies 24 candidate edge-of-field bioreactor sites (`Bioreactors070801050404`) and classifies each site by proximity (`Stream-Adjacent`, `Road-Ditch`, or `Upland-Buffer`).
5. Automates **`Bioreactor_sizing.pyt`** (`SingleScenarioSizingTool`) across **5 woodchip media presets** (`Standard Woodchip`, `Unscreened`, `Screened`, `Shredded Woodchip`, `Arborist Ash`) and **3 Hydraulic Retention Times** (`4.0`, `8.0`, `12.0` hours) to size 4:1 (L:W) trenches verified against Darcy's Law, generating oriented rectangular map polygons and per-site CSV tables.

---
## 2. AI USE
Gemini was used mostly when writing the codes. At first to understand ACPF the toolbox script was uploaded to the Gemini and asked to tell process involved in using the ACPF toolbox. 
Prompt used: "Help me understand how ACPF toolbox is used in siting the edge of field bioreactos"

After learning to use ACPF manually, automation was established to run the ACPF toolbox.
The new **`Bioreactor_sizing.pyt`** tool was created by including the mathematical calculations required.

AI was used for creating base for tool and refined overtime many time incorporating the values and steps that i wanted


## 3. Repository Contents & Large Data (CyBox Link)
Because the 1 m LiDAR DEM and ACPF V7 Pro toolbox exceed GitHub's 25 MB upload limit, large input datasets are hosted on ISU CyBox:
**CyBox Data Link:** https://iastate.box.com/s/9087xw8pvgmd7vfmv21xm8hp3mz7sssc


### Complete Project Folder Structure (`Timilsina_ACPF_Bioreactor_Project/`)
To rerun the workflow locally from scratch, download `Input_DEM/`, `ACPF_V7_Pro_032026/`, 
(optionally) `ACPF_Data/`(this is an otput from code ran earlier) from the CyBox link above and place them alongside the GitHub files so the root folder looks like this:

```text
Timilsina_ACPF_Bioreactor_Project/
├── ACPF_Bioreactor_Siting_sizing_4.ipynb   # [GitHub] Main automated workflow notebook (Sections 0–5)
├── Bioreactor_sizing.pyt                   # [GitHub] Custom Denitrifying Bioreactor Sizing Python Toolbox
├── README.md                               # [GitHub] Documentation, run order, arguments & AI log
├── ACPF_V7_Pro_032026/                     # [CyBox]  ACPF V7 Pro .atbx toolbox, helper scripts & CDL .dbf
├── Input_DEM/                              # [CyBox]  Local input LiDAR DEM directory
│   └── Timilsina_drgelder/
│       └── DEM_p070801050404.tif           #          Pre-cut 1.0 m LiDAR DEM (NAD_1983_UTM_Zone_15N)

```
There are other folders which contains following. If you want to cross check the results.
```text
├── Bioreactor_Sizing_CSVs/                 # [Cybox] Exported per-site sizing CSV tables (15 scenarios)
├── coderun                                 # [Cybox]  Trial Run of the code
└── ACPF_Data/                              # [CyBox / Auto-generated] Output geodatabase directory
    └── acpf070801050404.gdb
