library(ggplot2)
library(hexSticker)
library(showtext)

font_add_google("Courier Prime")
showtext_auto()

set.seed(2027)

# Helper: multi-octave fractal noise
fbm <- function(x, y, octaves = 5, freq0 = 5.2, decay = 0.50, seed = 42) {
  set.seed(seed)
  val <- rep(0, length(x))
  amp <- 1.0
  freq <- freq0
  for (i in seq_len(octaves)) {
    ang <- runif(1, 0, 2 * pi)
    ph1 <- runif(1, 0, 2 * pi)
    ph2 <- runif(1, 0, 2 * pi)
    xr  <- x * cos(ang) - y * sin(ang)
    yr  <- x * sin(ang) + y * cos(ang)
    val <- val + amp * (sin(freq * xr + ph1) * cos(freq * yr + ph2))
    freq <- freq * 2.05
    amp  <- amp * decay
  }
  val
}

# 1. High-res full-bleed hex-clipped grid
grid <- expand.grid(
  x = seq(-0.90, 0.90, length.out = 600),
  y = seq(-1.02, 1.02, length.out = 600)
)
grid <- subset(grid, abs(x) <= sqrt(3) / 2 & abs(y) + abs(x) / sqrt(3) <= 1)

# Shift UD & track slightly down so they sit cleanly below "langevinSSM"
y0 <- -0.10

# Seamless bimodal UD surface
raw_ud <- with(grid,
               exp(-((x + 0.28)^2 + (y - y0 + 0.14)^2) / 0.11) +
                 0.90 * exp(-((x - 0.28)^2 + (y - y0 - 0.10)^2) / 0.10)
)
taper <- with(grid, pmax(0, 1 - (x^2 + (y - y0)^2) / 0.72)^1.5)
grid$ud <- raw_ud * taper

# 2. Domain-warped coordinates for organic, fjord-like coves & headlands
wx <- fbm(grid$x, grid$y, octaves = 3, freq0 = 3.6, decay = 0.48, seed = 31)
wy <- fbm(grid$x, grid$y, octaves = 3, freq0 = 3.6, decay = 0.48, seed = 73)
xw <- grid$x + 0.070 * wx
yw <- grid$y + 0.070 * wy

noise_med  <- fbm(xw, yw, octaves = 3, freq0 = 4.8, decay = 0.48, seed = 108)
noise_fine <- fbm(xw, yw, octaves = 5, freq0 = 5.8, decay = 0.50, seed = 108)
noise_topo <- fbm(xw, yw, octaves = 5, freq0 = 5.0, decay = 0.52, seed = 215)

# Macro-shape: sweeping diagonal coast + smaller hooked cape + gentler bays + islets
base_land <- with(grid,
                  0.56 * (x - 0.16) - 0.78 * (y + 0.44) +
                    # Smaller, rounded cape jutting up toward the middle-right of the track
                    0.22 * exp(-((x - 0.24)^2 + (y + 0.27)^2) / 0.0085) -
                    # Tighter cove tucked under the left side of the cape
                    0.14 * exp(-((x - 0.06)^2 + (y + 0.40)^2) / 0.015) -
                    # Gentler bay to the right of the cape (keeps upper-right coast sweeping smoothly)
                    0.11 * exp(-((x - 0.46)^2 + (y + 0.20)^2) / 0.016) +
                    # Secondary headland at the bottom-left edge
                    0.15 * exp(-((x + 0.26)^2 + (y + 0.72)^2) / 0.018) +
                    # Tiny rocky islet just off the left side of the cape
                    0.24 * exp(-((x - 0.12)^2 + (y + 0.24)^2) / 0.0007)
)

# Ripple field tracks the coves/headlands smoothly
grid$land_ripple <- base_land + 0.065 * noise_med
# Coastline gets crisp, natural crags without sawtooth fuzz
grid$land_z      <- base_land + 0.090 * noise_fine

# Dense, flowing inland topographic contours
grid$elev <- with(grid,
                  0.42 * pmax(0, land_z) +
                    0.24 * exp(-((x - 0.24)^2 + (y + 0.30)^2) / 0.014) +
                    0.40 * exp(-((x - 0.54)^2 + (y + 0.38)^2) / 0.032) +
                    0.36 * exp(-((x - 0.78)^2 + (y + 0.14)^2) / 0.028) +
                    0.38 * exp(-((x - 0.16)^2 + (y + 0.68)^2) / 0.030) +
                    0.30 * exp(-((x + 0.22)^2 + (y + 0.78)^2) / 0.022) +
                    0.10 * noise_topo
)
grid$elev[grid$land_z <= 0] <- NA

# 3. Smooth organic latent path (cubic spline) staying in the water
wp_x <- c(-0.52, -0.32, -0.10,  0.10,  0.34,  0.22)
wp_y <- c(-0.34, -0.10, -0.22,  0.02,  0.14,  0.28) + y0
t_wp <- seq(0, 1, length.out = length(wp_x))
t_fine <- seq(0, 1, length.out = 200)

latent <- data.frame(
  x = spline(t_wp, wp_x, xout = t_fine, method = "natural")$y,
  y = spline(t_wp, wp_y, xout = t_fine, method = "natural")$y
)

# Noisy observations + links to their true latent states
set.seed(2027)
obs_idx <- seq(5, nrow(latent) - 5, by = 7)
obs <- data.frame(
  true_x = latent$x[obs_idx],
  true_y = latent$y[obs_idx],
  x      = latent$x[obs_idx] + rnorm(length(obs_idx), 0, 0.065),
  y      = latent$y[obs_idx] + rnorm(length(obs_idx), 0, 0.065)
)

# 4. Build the subplot
p <- ggplot() +
  # UD raster + subtle habitat contours
  geom_raster(data = grid, aes(x = x, y = y, fill = ud), interpolate = TRUE) +
  scale_fill_viridis_c(option = "viridis", guide = "none") +
  geom_contour(data = grid, aes(x = x, y = y, z = ud),
               breaks = seq(0.18, 0.90, by = 0.18),
               color = "white", alpha = 0.16, linewidth = 0.20) +
  # Tighter offshore buffer ripples hugging the coastline & fading outward
  geom_contour(data = grid, aes(x = x, y = y, z = land_ripple),
               breaks = -0.030, color = "#B988E0", alpha = 0.58, linewidth = 0.20) +
  geom_contour(data = grid, aes(x = x, y = y, z = land_ripple),
               breaks = -0.065, color = "#B988E0", alpha = 0.44, linewidth = 0.18) +
  geom_contour(data = grid, aes(x = x, y = y, z = land_ripple),
               breaks = -0.100, color = "#B988E0", alpha = 0.30, linewidth = 0.16) +
  geom_contour(data = grid, aes(x = x, y = y, z = land_ripple),
               breaks = -0.140, color = "#B988E0", alpha = 0.20, linewidth = 0.15) +
  geom_contour(data = grid, aes(x = x, y = y, z = land_ripple),
               breaks = -0.180, color = "#B988E0", alpha = 0.12, linewidth = 0.14) +
  # Dark slate landmass
  geom_raster(data = subset(grid, land_z > 0), aes(x = x, y = y),
              fill = "#1E2533") +
  # Dense, delicate topographic contour rings on land
  geom_contour(data = grid, aes(x = x, y = y, z = elev),
               breaks = seq(0.05, 0.95, by = 0.036),
               color = "#C89446", alpha = 0.42, linewidth = 0.13, na.rm = TRUE) +
  # Crisp, fine gold coastline
  geom_contour(data = grid, aes(x = x, y = y, z = land_z),
               breaks = 0,
               color = "#E8AA42", linewidth = 0.24) +
  # Faint error tethers + noisy observations
  geom_segment(data = obs, aes(x = x, y = y, xend = true_x, yend = true_y),
               color = "white", linewidth = 0.22, alpha = 0.35) +
  geom_point(data = obs, aes(x = x, y = y),
             color = "white", size = 0.55, alpha = 0.70) +
  # Dark halo + bold orange latent track
  geom_path(data = latent, aes(x = x, y = y),
            color = "#1A0526", linewidth = 1.6, alpha = 0.45, lineend = "round") +
  geom_path(data = latent, aes(x = x, y = y),
            color = "#FF9F1C", linewidth = 0.95, lineend = "round") +
  coord_fixed(expand = FALSE) +
  theme_void() +
  theme_transparent()

# 5. Generate the hex sticker
dir.create("man/figures", recursive = TRUE, showWarnings = FALSE)

sticker(
  subplot    = p,
  package    = "langevinSSM",
  p_size     = 16.5,
  p_y        = 1.46,
  p_color    = "#FF9F1C",
  p_family   = "Courier Prime",
  s_x        = 1.0,
  s_y        = 1.0,
  s_width    = 1.98,
  s_height   = 1.98,
  h_fill     = "#440154",
  h_color    = "#21918C",
  h_size     = 1.4,
  url        = "github.com/bmcclintock/langevinSSM",
  u_size     = 3.4,
  u_color    = "#C9C0D8",
  u_family   = "Courier Prime",
  filename   = "man/figures/logo.png",
  dpi        = 300
)
