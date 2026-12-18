#Functions to be used for plotting spatial model outputs
#Function to create map of a continuous spatial raster layer overlayed onto the BC Map
RC_Map <- function(RC_Layer, Legend_Label, layername, BC){
  RC_Plot <- ggplot(BC) + 
    geom_sf() + 
    geom_raster(data = RC_Layer, mapping = aes(x = x, y=y, fill = .data[[layername]])) + 
    coord_sf(crs = st_crs(3005)) + annotation_scale(location = "bl", width_hint = 0.5) + 
    annotation_north_arrow(location = "bl", which_north = "true", pad_x = unit(0.01, "in"), 
                           pad_y = unit(0.25, "in"), 
                           style = north_arrow_fancy_orienteering) + 
    theme_cowplot() + 
    xlim(c(1000000, 1300000)) + 
    ylim(c(220000, 665000)) + 
    scale_fill_continuous(type = "viridis", 
                          na.value = NA, name = Legend_Label , 
                          oob = scales::squish,
                          limits = c((round(minmax(RC_Layer)[1], digits = 2)-0.01),(round(minmax(RC_Layer)[2], digits = 2)+0.01)), breaks = c(round(minmax(RC_Layer)[1], digits = 2), round((minmax(RC_Layer)[1]+0.25*(minmax(RC_Layer)[2]-minmax(RC_Layer)[1])), digits = 2),round((minmax(RC_Layer)[1]+0.5*(minmax(RC_Layer)[2]-minmax(RC_Layer)[1])), digits = 2),round((minmax(RC_Layer)[1]+0.75*(minmax(RC_Layer)[2]-minmax(RC_Layer)[1])), digits = 2), round(minmax(RC_Layer)[2], digits = 2)), labels = c(as.character(round(minmax(RC_Layer)[1], digits = 2)), as.character(round(minmax(RC_Layer)[1]+0.25*(minmax(RC_Layer)[2]-minmax(RC_Layer)[1]), digits = 2)),as.character(round(minmax(RC_Layer)[1]+0.5*(minmax(RC_Layer)[2]-minmax(RC_Layer)[1]), digits = 2)),as.character(round(minmax(RC_Layer)[1]+0.75*(minmax(RC_Layer)[2]-minmax(RC_Layer)[1]), digits = 2)), as.character(round(minmax(RC_Layer)[2], digits = 2)))) + xlab(element_blank()) + ylab(element_blank()) + theme(legend.position = c(1,1), legend.title=element_text(size=11), legend.text = element_text(size=10), legend.text.align = 0, legend.title.align = 0, legend.justification = c("right","top"), legend.box.just = "right") + theme(panel.background = element_rect(fill = "#878c8c"))
  return(RC_Plot)
}

RC_Map_2 <- function(RC_Layer, Legend_Label, layername, BC){
  RC_Plot <- ggplot(BC) + 
    geom_sf() + 
    geom_raster(data = RC_Layer, mapping = aes(x = x, y=y, fill = .data[[layername]])) + 
    coord_sf(crs = st_crs(3005)) + annotation_scale(location = "bl", width_hint = 0.5) + 
    annotation_north_arrow(location = "bl", which_north = "true", pad_x = unit(0.01, "in"), 
                           pad_y = unit(0.25, "in"), 
                           style = north_arrow_fancy_orienteering) + 
    theme_cowplot() + 
    xlim(c(1000000, 1300000)) + 
    ylim(c(220000, 665000)) + 
    scale_fill_continuous(type = "viridis", 
                          na.value = NA, name = Legend_Label , 
                          limits = c(-100,100),
                          oob = scales::squish) + 
    xlab(element_blank()) + 
    ylab(element_blank()) + 
    theme(legend.position = c(1,1), legend.title=element_text(size=11), legend.text = element_text(size=10), legend.text.align = 0, legend.title.align = 0, legend.justification = c("right","top"), legend.box.just = "right") + theme(panel.background = element_rect(fill = "#878c8c"))
  return(RC_Plot)
}

#Function to create a map of a discrete (2-value) raster layer overlayed onto the BC Map
RD_Map <- function(RD_Layer, Legend_Label, BC){
  Kelp_Points <- terra::as.points(RD_Layer)
  Kelp_df <- st_as_sf(Kelp_Points) %>% dplyr::mutate(x = sf::st_coordinates(.)[,1], y = sf::st_coordinates(.)[,2]) %>% st_drop_geometry() %>% dplyr::filter(mean == 1)
  RD_Plot <- ggplot(BC) + geom_sf() + geom_raster(data = RD_Layer, mapping = aes(x = x, y=y, fill = mean)) + coord_sf(crs = st_crs(3005)) + annotation_scale(location = "bl", width_hint = 0.5) + annotation_north_arrow(location = "bl", which_north = "true", pad_x = unit(0.01, "in"), pad_y = unit(0.25, "in"), style = north_arrow_fancy_orienteering) + theme_cowplot() + xlim(c(1000000, 1300000)) + ylim(c(220000, 665000))+ scale_fill_manual(values = c(NA,"#55C667FF"), na.value = NA, name = element_blank(), labels = c(Legend_Label,""), na.translate = F) + xlab(element_blank()) + ylab(element_blank()) + theme(legend.position = c(0.6,0.9), legend.title=element_text(size=11), legend.text = element_text(size=10), legend.text.align = 0, legend.title.align = 0) + theme(panel.background = element_rect(fill = "#878c8c"))+ geom_point(data = Kelp_df, aes(x=x, y=y), color = "#55C667FF", size = 0.1, alpha = 0)
  RD_Plot_Hist <- ggExtra::ggMarginal(RD_Plot, type = "histogram", fill = "#55C667FF", bins = 50)
  return(RD_Plot_Hist)
}

#Function for splitting polygons
split_poly <- function(sf_poly, n_areas) {
  # Create random points
  points_rnd <- st_sample(sf_poly, size = 10000)
  # k-means clustering
  points <- do.call(rbind, st_geometry(points_rnd)) %>%
    as_tibble() %>% setNames(c("lon","lat"))
  k_means <- kmeans(points, centers = n_areas)
  # Create voronoi polygons
  voronoi_polys <- dismo::voronoi(k_means$centers, ext = sf_poly)
  # Clip to sf_poly
  crs(voronoi_polys) <- crs(sf_poly)
  voronoi_sf <- st_as_sf(voronoi_polys)
  equal_areas <- st_intersection(voronoi_sf, sf_poly)
  equal_areas$area <- st_area(equal_areas)
  return(equal_areas)
}

RD_Map_2 <- function(BC_Coast, SS_Mask, BP){
  #Create a coastal buffer of 1km?
  Coastal_Buffer <- terra::buffer((BC_Coast%>% terra::mask(SS_Mask) %>% terra::crop(SS_Mask)), width = 1000)
  #Split into smaller segments
  Split_Coastal_Buffer <- split_poly(st_as_sf(Coastal_Buffer), 1000)
  
  #Sample BP into my coastal buffer
  Buffer_1 <- terra::extract(BP, terra::vect(Split_Coastal_Buffer), fun = "sum", bind = TRUE, na.rm = TRUE, touches = TRUE)
  Buffer_2 <- terra::extract((BP*0+1), terra::vect(Split_Coastal_Buffer), fun = "sum", bind = TRUE, na.rm = TRUE, touches = TRUE)
  Buffer_1$perc <- Buffer_1$mean/Buffer_2$mean
  
  #Create a map of the buffer
  Buffer_Map <- ggplot() + geom_sf(data = Buffer_1, aes(fill = perc, color = perc), linewidth = 2) + scale_fill_distiller(name = "Proportion of \nsuitable habitat", palette = "Greens", na.value = "transparent", guide = "colourbar", limits = c(0, 1), oob = scales::squish, direction = 1) + scale_color_distiller(name = "Proportion of \nsuitable habitat", palette = "Greens", na.value = "transparent", guide = "colourbar", limits = c(0, 1), oob = scales::squish, direction = 1) + geom_sf(data = BC_Coast, color = "#878c8c", fill = "#e5e5e5") + annotation_scale(location = "bl", width_hint = 0.5) + annotation_north_arrow(location = "bl", which_north = "true", pad_x = unit(0.01, "in"), pad_y = unit(0.25, "in"), style = north_arrow_fancy_orienteering) + theme_cowplot() + xlim(c(1000000, 1300000)) + ylim(c(200000, 665000)) + theme(legend.position = c(1,1), legend.title=element_text(size=11), legend.text = element_text(size=10), legend.text.align = 0, legend.title.align = 0, legend.justification = c("right","top"), legend.box.just = "right") + theme(panel.background = element_rect(fill = "#878c8c"))
  
  return(Buffer_Map)
}