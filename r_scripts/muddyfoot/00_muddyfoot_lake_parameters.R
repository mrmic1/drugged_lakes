#==============================================================================
# Lake Muddyfoot - Lake outline parameters
#==============================================================================
# Purpose: Extract the boundary coordinates and basic geometry (area, centroid,
#          bounding box) of the Lake Muddyfoot outline for use in other scripts.
#          Moved here from 01_muddyfoot_data_cleaning.R so that lake parameters
#          are computed once, separately from the tracking data.
#
# Input:
#   ./data/lake_params/polygons/muddyfoot_polygon.gpkg (hand-digitised, WGS84)
# Output:
#   ./data/lake_params/muddyfoot_boundary_coordinates.csv (longitude, latitude)
#   ./data/lake_params/muddyfoot_coord_data.rds
#
# Area and centroid are computed in UTM zone 34N (metres). The previous version
# computed the area on longitude/latitude (geodesic, 638.5 m2); the projected
# area is 642.1 m2.
#==============================================================================

library(sf)

# Paths and constants ---------------------------------------------------------
polygon_file   <- "./data/lake_params/polygons/muddyfoot_polygon.gpkg"
lake_params_path <- "./data/lake_params/"
utm_crs <- 32634  # UTM zone 34N (metres)

# Note: to create or update the lake polygon (hand-digitised with mapedit):
# library(mapedit); library(mapview)
# muddyfoot_map <- mapedit::drawFeatures(map = mapview::mapView())
# st_write(muddyfoot_map, dsn = polygon_file, driver = "GPKG", delete_layer = TRUE)

#==============================================================================
# 1. LOAD POLYGON
#==============================================================================
muddyfoot_polygon <- st_read(polygon_file, quiet = TRUE)
stopifnot(nrow(muddyfoot_polygon) == 1, st_crs(muddyfoot_polygon) == st_crs(4326))
polygon_utm <- st_transform(muddyfoot_polygon, utm_crs)

#==============================================================================
# 2. BOUNDARY COORDINATES (longitude/latitude)
#==============================================================================
coords <- st_coordinates(muddyfoot_polygon)
lake_boundary_coords <- data.frame(longitude = coords[, "X"],
                                   latitude  = coords[, "Y"])

# Remove the duplicate closing point
if (nrow(lake_boundary_coords) > 1 &&
    all(lake_boundary_coords[1, ] == lake_boundary_coords[nrow(lake_boundary_coords), ])) {
  lake_boundary_coords <- lake_boundary_coords[-nrow(lake_boundary_coords), ]
}
message("Number of boundary points: ", nrow(lake_boundary_coords))

#==============================================================================
# 3. LAKE GEOMETRY (computed in metres)
#==============================================================================
area_m2 <- as.numeric(st_area(polygon_utm))
area_hectares <- area_m2 / 10000
centroid_lonlat <- st_coordinates(st_transform(st_centroid(st_geometry(polygon_utm)), 4326))
bbox <- st_bbox(muddyfoot_polygon)

message("Lake area: ", round(area_m2, 1), " m2 (", round(area_hectares, 4), " ha)")
message("Centroid: Lon ", round(centroid_lonlat[1], 6), ", Lat ", round(centroid_lonlat[2], 6))

#==============================================================================
# 4. SAVE
#==============================================================================
write.csv(lake_boundary_coords,
          paste0(lake_params_path, "muddyfoot_boundary_coordinates.csv"),
          row.names = FALSE)

muddyfoot_lake_data <- list(
  boundary_coords = lake_boundary_coords,
  centroid = c(longitude = unname(centroid_lonlat[1, "X"]),
               latitude  = unname(centroid_lonlat[1, "Y"])),
  area_hectares = area_hectares,
  area_m2 = area_m2,
  area_crs = "EPSG:32634 (UTM 34N)",
  bbox = as.list(bbox),
  num_points = nrow(lake_boundary_coords)
)
saveRDS(muddyfoot_lake_data, paste0(lake_params_path, "muddyfoot_coord_data.rds"))
message("Saved lake parameters to ", lake_params_path)
