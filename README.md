# 3D printing in high Arctic education and outreach
This Github is a collection of Python scripts, that can be used to create STL files from DEMs.

## Structure of the Repository
The structure for the Python files is as follow:
1. A collection of functions (The main script). Here for example: dem_to_stl_tiles.py and vector_to_stl.py
2. The script to execute the functions and set the input parameters: call_(...).py

## Specific infos per script:
### dem_to_stl_tiles.py:
Use to create a 3D model of a large area in a specific scale, e.g. whole of Svalbard in 1:100,000 scale. The script is creating tiles based on the input parameters
- Input:
  1. DEM, DSM or DTM raster file in the final extent
- Output: STL files of whole raster with desired scale and measuerements.
  
<img width="2048" height="1152" alt="signal-2026-06-24-091750" src="https://github.com/user-attachments/assets/88933bf4-30d6-4fa4-93e3-95d2283e7813" />



### vector_to_stl.py:
Use to create a 3D model in any predefined shape.
- Input:
  1. DEM, DSM or DTM raster file
  2. GeoPackage file
- Output: STL file of raster cropped with Geopackage file

---
This project was funded by iEarth and carried out at the University Center of Svalbard (UNIS).

Authors involved: Ronja Seitz, Mats Andersson, Erik Mannerfelt, Kim Senger


