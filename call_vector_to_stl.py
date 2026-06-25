from vector_to_stl import dem_vector_shape_to_stl

files = dem_vector_shape_to_stl(
    dem_path="E:/Ronja_3D_printing/0_Data/DSM/ibcao_v5_1_2025_400m_ice.tif",
    vector_path="E:/Ronja_3D_printing/0_Data/Crop_masks/crop_mask_arcticcircle.gpkg",
    output_stl="E:/Ronja_3D_printing/1_Models/Bathimetry_ArcticCircle.stl",
    vector_layer=None,
    vector_where=None,
    target_width_mm=150,
    fit_to="width",
    step=4,
    z_exaggeration=20.0,
    base_thickness_mm=2.0,
)

