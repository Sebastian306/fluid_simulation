#include "simulation.h"
#include <algorithm>
#include <cmath>
#include <iostream>

// Constructor
FluidSimulation::FluidSimulation(int grid_size, float viscosity, float diffusion, float timestep, std::vector<float> starting_dens)
    : N(grid_size), visc(viscosity), diff(diffusion), dt(timestep) {

    size = (N + 2) * (N + 2);

    // Allocate arrays
    u.resize(size, 0.0f);
    v.resize(size, 0.0f);
    u_prev.resize(size, 0.0f);
    v_prev.resize(size, 0.0f);
    for (int c = 0; c < colors_count; ++c) {
        dens_tab.push_back(std::vector<float>());
        dens_tab_prev.push_back(std::vector<float>());
        dens_tab_source.push_back(std::vector<float>());
        dens_tab[c].resize(size, starting_dens[c]);
        dens_tab_prev[c].resize(size, starting_dens[c]);
        dens_tab_source[c].resize(size, 0.0f);
    }

    // Allocate source arrays
    u_source.resize(size, 0.0f);
    v_source.resize(size, 0.0f);

    // Allocate obstacle parameter arrays
    is_obstacle.resize(size, false);
    u_ref_ind.resize(size, -1);
    v_ref_ind.resize(size, -1);

    refresh_obstacle_params();
}

void FluidSimulation::refresh_obstacle_params() {
    // Clear all obstacle parameters
    std::fill(is_obstacle.begin(), is_obstacle.end(), false);
    std::fill(u_ref_ind.begin(), u_ref_ind.end(), -1);
    std::fill(v_ref_ind.begin(), v_ref_ind.end(), -1);

    // Set boundary cells as obstacles with appropriate reference indices
    for(int i = 0; i < N + 2; ++i){
        // Bottom boundary (j=0)
        is_obstacle[IX(i, 0)] = true;
        v_ref_ind[IX(i, 0)] = IX(i, 1);

        // Top boundary (j=N+1)
        is_obstacle[IX(i, N + 1)] = true;
        v_ref_ind[IX(i, N + 1)] = IX(i, N);

        // Left boundary (i=0)
        is_obstacle[IX(0, i)] = true;
        u_ref_ind[IX(0, i)] = IX(1, i);

        // Right boundary (i=N+1)
        is_obstacle[IX(N + 1, i)] = true;
        u_ref_ind[IX(N + 1, i)] = IX(N, i);

        for (int c = 0; c < colors_count; ++c) {
            dens_tab[c][IX(i, 0)] = 0;
            dens_tab_prev[c][IX(i, 0)] = 0;
            dens_tab[c][IX(i, N + 1)] = 0;
            dens_tab_prev[c][IX(i, N + 1)] = 0;
            dens_tab[c][IX(0, i)] = 0;
            dens_tab_prev[c][IX(0, i)] = 0;
            dens_tab[c][IX(N + 1, i)] = 0;
            dens_tab_prev[c][IX(N + 1, i)] = 0;
        }
    }
}

// Add source to field
void FluidSimulation::add_source(float* x, const float* s, float dt, bool limit) {
    for (int i = 0; i < size; i++) {
        x[i] += dt * s[i];
        if(limit && x[i] < 0) {
            x[i] = 0;
        }
    }
}

float FluidSimulation::get_field(int i, int j, const float* field, FieldType type) const {
    int ind = IX(i, j);

    if (is_obstacle[ind]) {
        if (type == FieldType::NONE) {
            // For density, return average of neighboring cells
            int count = 0;
            float sum = 0.0f;
            if (u_ref_ind[ind] != -1) {
                sum += field[u_ref_ind[ind]];
                count++;
            }
            if (v_ref_ind[ind] != -1) {
                sum += field[v_ref_ind[ind]];
                count++;
            }
            if (count > 0) {
                return sum / count;
            }
            return 0.0f;
        } else if (type == FieldType::HORIZONTAL) {
            // Bounce from obstacle
            if (u_ref_ind[ind] == -1) {
                if (v_ref_ind[ind] == -1)
                    return 0.0f;
                return field[v_ref_ind[ind]];
            }
            return -field[u_ref_ind[ind]];
        } else if (type == FieldType::VERTICAL) {
            // Bounce from obstacle
            if (v_ref_ind[ind] == -1) {
                if (u_ref_ind[ind] == -1)
                    return 0.0f;
                return field[u_ref_ind[ind]];
            }
            return -field[v_ref_ind[ind]];
        }
    }

    return field[ind];
}

// Diffuse using Gauss-Seidel relaxation
void FluidSimulation::diffuse(FieldType b, float* x, const float* x0, float diff, float dt) {
    float a = dt * diff * N * N;

    // 20 iterations of Gauss-Seidel relaxation
    for (int k = 0; k < 20; k++) {
        for (int i = 1; i <= N; i++) {
            for (int j = 1; j <= N; j++) {
                // x[IX(i, j)] = (x0[IX(i, j)] + a * (x[IX(i-1, j)] + x[IX(i+1, j)] + x[IX(i, j-1)] + x[IX(i, j+1)])) / (1 + 4*a);
                if (!is_obstacle[IX(i, j)]) {
                    x[IX(i, j)] = (x0[IX(i, j)] + a * (get_field(i-1, j, x, b) + get_field(i+1, j, x, b) +
                                                         get_field(i, j-1, x, b) + get_field(i, j+1, x, b))) / (1 + 4*a);
                }
            }
        }
    }
}

// Advect using semi-Lagrangian method
void FluidSimulation::advect(FieldType b, float* d, const float* d0, const float* u, const float* v, float dt) {
    float dt0 = dt * N;

    for (int i = 1; i <= N; i++) {
        for (int j = 1; j <= N; j++) {
            if (is_obstacle[IX(i, j)]) {
                continue; // Skip obstacle cells
            }
            // Trace particle backwards in time
            float x = i - dt0 * u[IX(i, j)];
            float y = j - dt0 * v[IX(i, j)];

            // Clamp to grid boundaries
            if (x < 0.5f) x = 0.5f;
            if (x > N + 0.5f) x = N + 0.5f;
            int i0 = (int)x;
            int i1 = i0 + 1;

            if (y < 0.5f) y = 0.5f;
            if (y > N + 0.5f) y = N + 0.5f;
            int j0 = (int)y;
            int j1 = j0 + 1;

            // Bilinear interpolation
            float s1 = x - i0;
            float s0 = 1 - s1;
            float t1 = y - j0;
            float t0 = 1 - t1;

            d[IX(i, j)] = s0 * (t0 * get_field(i0, j0, d0, b) + t1 * get_field(i0, j1, d0, b)) +
                          s1 * (t0 * get_field(i1, j0, d0, b) + t1 * get_field(i1, j1, d0, b));
        }
    }
}

void FluidSimulation::copy_pressure(float* p) {
    for (int i = 0; i < N + 2; i++) {
        for (int j = 0; j < N + 2; j++) {
            if (is_obstacle[IX(i, j)]) {
                int count = 0;
                float sum = 0.0f;
                if (u_ref_ind[IX(i, j)] != -1) {
                    sum += p[u_ref_ind[IX(i, j)]];
                    count++;
                }
                if (v_ref_ind[IX(i, j)] != -1) {
                    sum += p[v_ref_ind[IX(i, j)]];
                    count++;
                }
                if (count > 0) {
                    p[IX(i, j)] = sum / count;
                }
            }
        }
    }
}

// Project velocity field to be mass-conserving (divergence-free)
void FluidSimulation::project(float* u, float* v, float* p, float* div) {
    float h = 1.0f / N;

    // Compute divergence
    for (int i = 1; i <= N; i++) {
        for (int j = 1; j <= N; j++) {
            div[IX(i, j)] = -0.5f * h * (get_field(i+1, j, u, FieldType::HORIZONTAL) - get_field(i-1, j, u, FieldType::HORIZONTAL) +
                                          get_field(i, j+1, v, FieldType::VERTICAL) - get_field(i, j-1, v, FieldType::VERTICAL));
            p[IX(i, j)] = 0;
        }
    }

    // Solve Poisson equation using Gauss-Seidel
    for (int k = 0; k < 20; k++) {
        for (int i = 1; i <= N; i++) {
            for (int j = 1; j <= N; j++) {
               p[IX(i, j)] = (get_field(i, j, div, FieldType::NONE) + get_field(i-1, j, p, FieldType::NONE) +
                               get_field(i+1, j, p, FieldType::NONE) +
                               get_field(i, j-1, p, FieldType::NONE) + get_field(i, j+1, p, FieldType::NONE)) / 4;
            }
        }
    }

    // Subtract gradient of pressure
    for (int i = 1; i <= N; i++) {
        for (int j = 1; j <= N; j++) {
            u[IX(i, j)] -= 0.5f * (get_field(i+1, j, p, FieldType::NONE) - get_field(i-1, j, p, FieldType::NONE)) / h;
            v[IX(i, j)] -= 0.5f * (get_field(i, j+1, p, FieldType::NONE) - get_field(i, j-1, p, FieldType::NONE)) / h;
        }
    }
}


// Density step
void FluidSimulation::dens_step(float* x, float* x0, const float* u, const float* v, float diff, float dt) {
    add_source(x, x0, dt, true);
    std::swap(x0, x);
    diffuse(FieldType::NONE, x, x0, diff, dt);
    std::swap(x0, x);
    advect(FieldType::NONE, x, x0, u, v, dt);
}

// Velocity step
void FluidSimulation::vel_step(float* u, float* v, float* u0, float* v0, float visc, float dt) {
    add_source(u, u0, dt, false);
    add_source(v, v0, dt, false);
    std::swap(u0, u);
    diffuse(FieldType::HORIZONTAL, u, u0, visc, dt);
    std::swap(v0, v);
    diffuse(FieldType::VERTICAL, v, v0, visc, dt);
    project(u, v, u0, v0);
    std::swap(u0, u);
    std::swap(v0, v);
    advect(FieldType::HORIZONTAL, u, u0, u0, v0, dt);
    advect(FieldType::VERTICAL, v, v0, u0, v0, dt);
    project(u, v, u0, v0);
}


// init obstacle params grid
void FluidSimulation::init_obstacle_params() {
    refresh_obstacle_params();
    std::vector<bool> is_solid(size, false);
    for(int i = 0; i< N + 2; ++i){
        is_solid[IX(i, 0)] = true;
        is_solid[IX(i, N + 1)] = true;
        is_solid[IX(0, i)] = true;
        is_solid[IX(N + 1, i)] = true;
    }
    
    // Mark obstacle cells
    for (int i = 0; i < N + 2; i++) {
        for (int j = 0; j < N + 2; j++) {
            float x_pos = (i - 0.5f);
            float y_pos = (j - 0.5f);
            for (const auto& obs : obstacles) {
                float dist = std::sqrt((x_pos - obs.x) * (x_pos - obs.x) 
                        + (y_pos - obs.y) * (y_pos - obs.y)) - obs.radius;
                if (dist < 0.0f) {
                    is_solid[IX(i, j)] = true;
                    break;
                }
            }
        }
    }

    // Clear obstacle cells with 3 or more fluid neighbors
    for (int i = 1; i <= N; i++) {
        for (int j = 1; j <= N; j++) {
            if (is_solid[IX(i, j)]) {
                int fluid_neighbors = 0;
                if (!is_solid[IX(i-1, j)]) fluid_neighbors++;
                if (!is_solid[IX(i+1, j)]) fluid_neighbors++;
                if (!is_solid[IX(i, j-1)]) fluid_neighbors++;
                if (!is_solid[IX(i, j+1)]) fluid_neighbors++;
                if (fluid_neighbors >= 3) {
                    is_solid[IX(i, j)] = false;
                }
            }
        }
    }

    // Compute obstacle parameters
    for (int i = 1; i <= N; i++) {
        for (int j = 1; j <= N; j++) {
            if (is_solid[IX(i, j)]) {
                int idx = IX(i, j);
                is_obstacle[idx] = true;
                for (int c = 0; c < colors_count; ++c) {
                    dens_tab[c][idx] = 0;
                    dens_tab_prev[c][idx] = 0;
                }

                // Find reference indices for u and v
                if (!is_solid[IX(i-1, j)]) {
                    u_ref_ind[idx] = IX(i-1, j);
                }
                if (!is_solid[IX(i+1, j)]) {
                    u_ref_ind[idx] = IX(i+1, j);
                }
                if (!is_solid[IX(i, j-1)]) {
                    v_ref_ind[idx] = IX(i, j-1);
                }
                if (!is_solid[IX(i, j+1)]) {
                    v_ref_ind[idx] = IX(i, j+1);
                }
            }
        }
    }
}
