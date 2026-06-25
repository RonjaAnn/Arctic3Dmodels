from email.policy import default

from dem_to_stl_tiles import dem_to_stl_tiles

files = dem_to_stl_tiles(
    dem_path="G:/My Drive/Work/Kim_3D_printing/Data/NP_S0_DTM50/NP_S0_DTM50/S0_DTM50_cropped.tif",
    output_dir="G:/My Drive/Work/Kim_3D_printing/Test3",
    xy_scale=0.01,              # 1:100,000 if DEM units are meters
    tile_px=600,                # 600 px × 50 m = 30 km = 300 mm
    z_exaggeration=2.0,
    base_thickness_mm=4.0,
    prefix="Svalbard_100000",
)

print("Created STL files:")
for f in files:
    print(f)