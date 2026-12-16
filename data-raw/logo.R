library(ggplot2)
library(hexSticker)
library(showtext)

# Modern monospace font with crisp bold weight (or swap for "Courier Prime")
font_add_google("Courier Prime")
showtext_auto()

set.seed(2027)

# 1. Seamless UD surface that fades smoothly to 0 before the hex boundary
grid <- expand.grid(
  x = seq(-1, 1, length.out = 300),
  y = seq(-1, 1, length.out = 300)
)
grid <- subset(grid, abs(x) <= sqrt(3) / 2 & abs(y) + abs(x) / sqrt(3) <= 1)

# Bimodal habitat surface + smooth radial taper so edges match #440154 exactly
raw_ud <- with(grid,
               exp(-((x + 0.28)^2 + (y + 0.14)^2) / 0.11) +
                 0.90 * exp(-((x - 0.28)^2 + (y - 0.10)^2) / 0.10)
)
taper <- with(grid, pmax(0, 1 - (x^2 + y^2) / 0.72)^1.5)
grid$ud <- raw_ud * taper

# 2. Smooth organic latent path (cubic spline) winding through both peaks
wp_x <- c(-0.52, -0.32, -0.10,  0.10,  0.34,  0.22)
wp_y <- c(-0.34, -0.10, -0.22,  0.02,  0.14,  0.28)
t_wp <- seq(0, 1, length.out = length(wp_x))
t_fine <- seq(0, 1, length.out = 200)

latent <- data.frame(
  x = spline(t_wp, wp_x, xout = t_fine, method = "natural")$y,
  y = spline(t_wp, wp_y, xout = t_fine, method = "natural")$y
)

# Noisy observations + links to their true latent states
obs_idx <- seq(5, nrow(latent) - 5, by = 7)
obs <- data.frame(
  true_x = latent$x[obs_idx],
  true_y = latent$y[obs_idx],
  x      = latent$x[obs_idx] + rnorm(length(obs_idx), 0, 0.065),
  y      = latent$y[obs_idx] + rnorm(length(obs_idx), 0, 0.065)
)

# 3. Build the subplot
p <- ggplot() +
  geom_raster(data = grid, aes(x = x, y = y, fill = ud), interpolate = TRUE) +
  scale_fill_viridis_c(option = "viridis", guide = "none") +
  # Subtle contour lines for a clean, scientific topographic feel
  geom_contour(data = grid, aes(x = x, y = y, z = ud),
               breaks = seq(0.18, 0.90, by = 0.18),
               color = "white", alpha = 0.16, linewidth = 0.22) +
  # Faint error tethers from noisy fixes to latent path
  geom_segment(data = obs, aes(x = x, y = y, xend = true_x, yend = true_y),
               color = "white", linewidth = 0.22, alpha = 0.35) +
  geom_point(data = obs, aes(x = x, y = y),
             color = "white", size = 0.55, alpha = 0.70) +
  # Dark halo under the orange track so it pops over the bright yellow peaks
  geom_path(data = latent, aes(x = x, y = y),
            color = "#1A0526", linewidth = 1.6, alpha = 0.45, lineend = "round") +
  geom_path(data = latent, aes(x = x, y = y),
            color = "#FF9F1C", linewidth = 0.95, lineend = "round") +
  coord_fixed() +
  theme_void() +
  theme_transparent()

# 4. Generate the hex sticker
dir.create("man/figures", recursive = TRUE, showWarnings = FALSE)

sticker(
  subplot    = p,
  package    = "langevinSSM",
  p_size     = 16.5,
  p_y        = 1.46,
  p_color    = "#FF9F1C",
  p_family   = "Courier Prime",
  #p_fontface = "bold",
  s_x        = 1.0,
  s_y        = 0.88,
  s_width    = 1.78,
  s_height   = 1.78,
  h_fill     = "#440154",   # exact viridis minimum -> zero inner-hex seam
  h_color    = "#21918C",   # crisp orange frame matching the latent track
  h_size     = 1.4,
  url        = "github.com/bmcclintock/langevinSSM",
  u_size     = 3.4,
  u_color    = "#C9C0D8",
  u_family   = "jbmono",
  filename   = "man/figures/logo.png",
  dpi        = 300
)
