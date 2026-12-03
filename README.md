# 3D printing in high Arctic education and outreach
This Github is a collection of Python scripts, that can be used to create STL files for 3D printing from DEMs.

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
  
<p align="center">
  <img src="assets/Svalbard_100000_tiles_image.jpg" alt="Tiling Demo" width="700">
</p>

<p align="center">
  <em>Example output after printing from dem_to_stl_tiles.py. Salbard in 1:100.000 scale.</em>
</p>


### vector_to_stl.py:
Use to create a 3D model in any predefined shape.
- Input:
  1. DEM, DSM or DTM raster file
  2. GeoPackage file
- Output: STL file of raster cropped with Geopackage file

  <p align="center">
  <img src="assets/Arctic_Bathimetry_3D.jpg" alt="Tiling Demo" width="700">
</p>

<p align="center">
  <em> Bathimetry 3D model within the arctic circle.</em>
</p>

## Next steps:

After creating the STL files they can be used to create the 3D file for printing them. We used the slicing software Prusa Slicer (https://github.com/prusa3d/PrusaSlicer.git) and Prusa 3D printers with PLA filament.

---
This project was funded by iEarth and carried out at the University Center of Svalbard (UNIS).

Authors involved: Ronja Seitz, Mats Andersson, Erik Mannerfelt, Kim Senger


