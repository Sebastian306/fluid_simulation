#include "simulation.h"
#include <algorithm>

// Public interface implementation

void FluidSimulation::step() {
    // Apply sources and evolve velocity
    vel_step(u.data(), v.data(), u_source.data(), v_source.data(), visc, dt);

    // Apply sources and evolve density
    for (int i = 0; i < 3; ++i) {
        dens_step(dens_tab[i].data(), dens_tab_source[i].data(), u.data(), v.data(), diff, dt);
    }

    // Clear source arrays for next step
    std::fill(u_source.begin(), u_source.end(), 0.0f);
    std::fill(v_source.begin(), v_source.end(), 0.0f);
    for (int i = 0; i < 3; ++i) {
        std::fill(dens_tab_source[i].begin(), dens_tab_source[i].end(), 0.0f);
    }
}

void FluidSimulation::add_density(int x, int y, int color, float amount) {
    if (x >= 0 && x < N && y >= 0 && y < N) {
        dens_tab_source[color][IX(x+1, y+1)] += amount;
    }
}

void FluidSimulation::add_velocity(int x, int y, float force_x, float force_y) {
    if (x >= 0 && x < N && y >= 0 && y < N) {
        int index = IX(x+1, y+1);
        u_source[index] += force_x;
        v_source[index] += force_y;
    }
}

float FluidSimulation::get_density(int x, int y, int color) const {
    if (x >= 0 && x < N && y >= 0 && y < N) {
        return dens_tab[color][IX(x+1, y+1)];
    }
    return 0.0f;
}

std::pair<float, float> FluidSimulation::get_velocity(int x, int y) const {
    if (x >= 0 && x < N && y >= 0 && y < N) {
        int index = IX(x+1, y+1);
        return {u[index], v[index]};
    }
    return {0.0f, 0.0f};
}

py::array_t<float> FluidSimulation::get_density_field() const {
    auto result = py::array_t<float>({N, N, colors_count});
    auto buf = result.request();
    float* ptr = static_cast<float*>(buf.ptr);

    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            for (int c = 0; c < colors_count; ++c) {
                ptr[i * N * colors_count + j * colors_count + c] = dens_tab[c][IX(i+1, j+1)];
            }
        }
    }

    return result;
}

py::array_t<float> FluidSimulation::get_velocity_field() const {
    auto result = py::array_t<float>({N, N, 2});
    auto buf = result.request();
    float* ptr = static_cast<float*>(buf.ptr);

    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            int idx = (i * N + j) * 2;
            int grid_idx = IX(i+1, j+1);
            ptr[idx] = u[grid_idx];
            ptr[idx + 1] = v[grid_idx];
        }
    }

    return result;
}

py::array_t<float> FluidSimulation::get_density_field_full() const {
    auto result = py::array_t<float>({N+2, N+2, 3});
    auto buf = result.request();
    float* ptr = static_cast<float*>(buf.ptr);

    for (int i = 0; i < N+2; i++) {
        for (int j = 0; j < N+2; j++) {
            for (int c = 0; c < colors_count; ++c) {
                ptr[i * (N+2) * colors_count + j * colors_count + c] = dens_tab[c][IX(i, j)];
            }
        }
    }

    return result;
}

py::array_t<float> FluidSimulation::get_velocity_field_full() const {
    auto result = py::array_t<float>({N+2, N+2, 2});
    auto buf = result.request();
    float* ptr = static_cast<float*>(buf.ptr);

    for (int i = 0; i < N+2; i++) {
        for (int j = 0; j < N+2; j++) {
            int idx = (i * (N+2) + j) * 2;
            ptr[idx] = get_field(i, j, u.data(), FieldType::HORIZONTAL);
            ptr[idx + 1] = get_field(i, j, v.data(), FieldType::VERTICAL);
        }
    }

    return result;
}

void FluidSimulation::reset() {
    std::fill(u.begin(), u.end(), 0.0f);
    std::fill(v.begin(), v.end(), 0.0f);
    std::fill(u_prev.begin(), u_prev.end(), 0.0f);
    std::fill(v_prev.begin(), v_prev.end(), 0.0f);
    for (int c = 0 ; c < colors_count; ++c) {
        std::fill(dens_tab[c].begin(), dens_tab[c].end(), 0.0f);
        std::fill(dens_tab_prev[c].begin(), dens_tab_prev[c].end(), 0.0f);
        std::fill(dens_tab_source[c].begin(), dens_tab_source[c].end(), 0.0f);
    }
    std::fill(u_source.begin(), u_source.end(), 0.0f);
    std::fill(v_source.begin(), v_source.end(), 0.0f);
}

// Add obstacle to the simulation
void FluidSimulation::add_obstacle(float x, float y, float radius) {
    obstacles.emplace_back(x, y, radius);
    init_obstacle_params();
}
