"""
Example usage of the fluid simulation
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
import fluid_simulation
import matplotlib.colors as colors

MAX_ARROW_LENGTH = 0.1
VECTOR_FIELD_SCALE = 0.01
N = 128  # Grid size
N_DISPLAY = 128  # Display size for velocity field
SUBSAMPLE = 4

def main_debug():
    """Debug display mode - shows (N+2) x (N+2) grid (WITH boundaries)"""
    sim = fluid_simulation.FluidSimulation(
        grid_size=N,
        viscosity=0.0001,
        diffusion=0.0004,
        timestep=0.1,
        starting_dens=[0.2, 0, 0]  # RGB starting density
    )
    sim.add_obstacle(N//5*2, N//2, 10)
    sim.add_obstacle(N//5*3, N//2, 10)
    sim.add_obstacle(N//2, N//5*4, 10)

    display_size = N + 2

    # Set up visualization
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    # Initial density visualization (RGB)
    dens_img = ax1.imshow(np.zeros((display_size, display_size, 3)), vmin=0, vmax=1, origin='lower')
    ax1.set_title(f'Density RGB (N+2={display_size}) [DEBUG: WITH BOUNDARIES]')
    ax1.axis('off')

    # Initial velocity visualization with log scale coloring
    # Create grid for full field including boundaries
    x, y = np.meshgrid(np.arange(display_size), np.arange(display_size))

    # Subsample for quiver arrows
    x_sub = x[::SUBSAMPLE, ::SUBSAMPLE]
    y_sub = y[::SUBSAMPLE, ::SUBSAMPLE]
    vel_u_init = np.zeros_like(x_sub, dtype=float)
    vel_v_init = np.zeros_like(x_sub, dtype=float)
    vel_magnitude_init = np.ones_like(x_sub, dtype=float) * 1e-10

    # Use log normalization for color mapping
    norm = colors.LogNorm(vmin=1e-3, vmax=10.0)
    quiver = ax2.quiver(x_sub, y_sub,
                        vel_u_init,
                        vel_v_init,
                        vel_magnitude_init,
                        cmap='viridis',
                        norm=norm,
                        scale=VECTOR_FIELD_SCALE,
                        scale_units='xy',
                        angles='xy')
    fig.colorbar(quiver, ax=ax2, label='Velocity Magnitude (log scale)')
    ax2.set_title(f'Velocity Field (log scale) (N+2={display_size}) [DEBUG: WITH BOUNDARIES]')
    ax2.set_xlim(0, display_size)
    ax2.set_ylim(0, display_size)
    ax2.axis('off')

    def update(frame):
        # Add density and velocity sources
        if frame < 200:
            # Add density source at center
            cy, cx = N // 2, N // 4
            for i in range(-5, 6):
                for j in range(-5, 6):
                    if 0 <= cy + i < N and 0 <= cx + j < N:
                        sim.add_density(cy + i, cx + j, 0, -100000)
                        sim.add_density(cy + i, cx + j, 1, -100000)
                        sim.add_density(cy + i, cx + j, 2, -100000)

            # Add velocity toward center of density source, proportional to one over square of distance
            for i in range(N):
                for j in range(N):
                    dy = cy - i
                    dx = cx - j
                    dist_sq = dx * dx + dy * dy + 1e-5  # Avoid division by zero
                    force = 1000.0 / dist_sq
                    if force > 5.0:
                        force = 5.0
                    sim.add_velocity(i, j, force * (dy / np.sqrt(dist_sq)), force * (dx / np.sqrt(dist_sq)))

        # Add GREEN and BLUE sources at other locations
        if frame < 200:
            # GREEN source
            cy_1, cx_1 = N// 4, N * 3 // 4
            cy_2, cx_2 = N // 2, N * 8 // 9
            change_speed = 10
            source_amount = 80
            for i in range(-3, 4):
                for j in range(-3, 4):
                    if 0 <= cy_1 + i < N and 0 <= cx_1 + j < N:
                        sim.add_density(cy_1 + i, cx_1 + j, 0, int(source_amount * np.sin(frame / change_speed)))
                        sim.add_density(cy_1 + i, cx_1 + j, 1, int(source_amount * np.cos(frame / change_speed)))
                    if 0 <= cy_2 + i < N and 0 <= cx_2 + j < N:
                        sim.add_density(cy_2 + i, cx_2 + j, 1, int(source_amount * np.sin(frame / change_speed)))
                        sim.add_density(cy_2 + i, cx_2 + j, 2, int(source_amount * np.cos(frame / change_speed)))
        # Step simulation
        sim.step()

        # Get full fields (with boundaries)
        density = sim.get_density_field_full()  # Shape: (N+2, N+2, 3)
        velocity = sim.get_velocity_field_full()

        if frame % 20 == 0:
            print(f"Frame {frame}")
            print(f"Sum of density R: {np.sum(density[:,:,0])}, G: {np.sum(density[:,:,1])}, B: {np.sum(density[:,:,2])}")

        # Normalize density for RGB display
        density_rgb = np.clip(density, 0, 1)

        # Update visualizations
        dens_img.set_array(density_rgb)

        # Subsample velocity field for quiver display (must match initialization!)
        vel_u = velocity[::SUBSAMPLE, ::SUBSAMPLE, 0]
        vel_v = velocity[::SUBSAMPLE, ::SUBSAMPLE, 1]
        vel_magnitude = np.sqrt(vel_u**2 + vel_v**2) + 1e-10

        # Scale logarithmically
        log_scale = np.log10(vel_magnitude + 1.0) / vel_magnitude
        vel_u_scaled = vel_u * log_scale
        vel_v_scaled = vel_v * log_scale

        # Clip arrow length to maximum value
        clip_factor = np.minimum(1.0, MAX_ARROW_LENGTH / (vel_magnitude * log_scale + 1e-10))

        vel_u_scaled = vel_u_scaled * clip_factor
        vel_v_scaled = vel_v_scaled * clip_factor

        quiver.set_UVC(vel_v_scaled, vel_u_scaled, vel_magnitude)

        return dens_img, quiver

    # Create animation
    anim = FuncAnimation(fig, update, frames=300, interval=50, blit=True)

    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    # Choose which mode to run:
    # main()        - Normal mode (N x N, without boundaries)
    # main_debug()  - Debug mode (N+2 x N+2, WITH boundaries)

    main_debug()  # Change this to main() for normal mode
