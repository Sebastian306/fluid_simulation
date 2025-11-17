#pragma once

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <vector>
#include <cstring>

namespace py = pybind11;

enum class FieldType {
    NONE = 0,           // Not a velocity field
    HORIZONTAL = 1,     // Horizontal velocity (invert at vertical walls)
    VERTICAL = 2        // Vertical velocity (invert at horizontal walls)
};

struct Obstacle {
    float x;
    float y;
    float radius;

    Obstacle() : x(0.0f), y(0.0f), radius(0.0f) {}
    Obstacle(float x_, float y_, float r) : x(x_), y(y_), radius(r) {}
};

class FluidSimulation {
private:
    int N;  // Grid size (NxN cells)
    int size;  // Total array size (N+2)*(N+2)
    const int colors_count = 3;

    // Velocity field components
    std::vector<float> u, v;        // Current velocity
    std::vector<float> u_prev, v_prev;  // Previous velocity (work buffers)

    // Density field
    std::vector<std::vector<float>> dens_tab;        // Current density
    std::vector<std::vector<float>> dens_tab_prev;   // Previous density (work buffer)

    // Source arrays
    std::vector<float> u_source, v_source;   // Velocity sources/forces
    std::vector<std::vector<float>> dens_tab_source;          // Density sources

    // Arrays of obstacles
    std::vector<Obstacle> obstacles;
    // Grid parameters for obstacles (3 vectors of size 'size')
    std::vector<bool> is_obstacle;      // Whether cell is an obstacle
    std::vector<int> u_ref_ind;         // Reference index for u velocity (-1 if none)
    std::vector<int> v_ref_ind;         // Reference index for v velocity (-1 if none)

    // Simulation parameters
    float visc;  // Viscosity
    float diff;  // Diffusion rate
    float dt;    // Time step

    // Helper functions
    inline int IX(int i, int j) const { return i + (N + 2) * j; }

    void add_source(float* x, const float* s, float dt, bool limit);
    float get_field(int i, int j, const float* field, FieldType type) const;
    void diffuse(FieldType b, float* x, const float* x0, float diff, float dt);
    void advect(FieldType b, float* d, const float* d0, const float* u, const float* v, float dt);
    void project(float* u, float* v, float* p, float* div);
    void init_obstacle_params();
    void copy_pressure(float* p);

    void dens_step(float* x, float* x0, const float* u, const float* v, float diff, float dt);
    void vel_step(float* u, float* v, float* u0, float* v0, float visc, float dt);
    void refresh_obstacle_params();

public:
    FluidSimulation(int grid_size, float viscosity, float diffusion, float timestep, std::vector<float> starting_dens);

    // Single simulation step
    void step();

    // Add density source
    void add_density(int x, int y, int color, float amount);

    // Add velocity force
    void add_velocity(int x, int y, float force_x, float force_y);

    // Get density at grid position
    float get_density(int x, int y, int color) const;

    // Add obstacle
    void add_obstacle(float x, float y, float radius);

    // Get velocity at grid position
    std::pair<float, float> get_velocity(int x, int y) const;

    // Get entire density field as numpy array (N x N, without boundaries)
    py::array_t<float> get_density_field() const;

    // Get entire velocity field as numpy array (N x N x 2, without boundaries)
    py::array_t<float> get_velocity_field() const;

    // Get full density field including boundaries as numpy array ((N+2) x (N+2))
    py::array_t<float> get_density_field_full() const;

    // Get full velocity field including boundaries as numpy array ((N+2) x (N+2) x 2)
    py::array_t<float> get_velocity_field_full() const;

    // Get obstacle parameters field for debugging
    py::array_t<float> get_obstacle_params() const;

    // Reset simulation
    void reset();

    // Getters for parameters
    int get_grid_size() const { return N; }
    float get_viscosity() const { return visc; }
    float get_diffusion() const { return diff; }
    float get_timestep() const { return dt; }
};
