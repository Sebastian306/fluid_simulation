#include "simulation.h"
#include <pybind11/stl.h>

// Python bindings
PYBIND11_MODULE(fluid_simulation, m) {
    m.doc() = "Stable fluid simulation based on Jos Stam's method";

    py::class_<FluidSimulation>(m, "FluidSimulation")
        .def(py::init<int, float, float, float, std::vector<float>>(),
             py::arg("grid_size") = 64,
             py::arg("viscosity") = 0.0f,
             py::arg("diffusion") = 0.0f,
             py::arg("timestep") = 0.1f,
             py::arg("starting_dens"))
        .def("step", &FluidSimulation::step, "Perform one simulation step")
        .def("add_density", &FluidSimulation::add_density,
             py::arg("x"), py::arg("y"), py::arg("color"), py::arg("amount"),
             "Add density with given color number at grid position (x, y)")
        .def("add_velocity", &FluidSimulation::add_velocity,
             py::arg("x"), py::arg("y"), py::arg("force_x"), py::arg("force_y"),
             "Add velocity force at grid position (x, y)")
        .def("add_obstacle", &FluidSimulation::add_obstacle,
             py::arg("x"), py::arg("y"), py::arg("radius"),
             "Add obstacle at position (x, y) with given radius")
        .def("get_density", &FluidSimulation::get_density,
             py::arg("x"), py::arg("y"), py::arg("color"),
             "Get density at grid position (x, y) and for given color")
        .def("get_velocity", &FluidSimulation::get_velocity,
             py::arg("x"), py::arg("y"),
             "Get velocity at grid position (x, y)")
        .def("get_density_field", &FluidSimulation::get_density_field,
             "Get entire density field as numpy array (N x N x 3, without boundaries)")
        .def("get_velocity_field", &FluidSimulation::get_velocity_field,
             "Get entire velocity field as numpy array (N x N x 2, without boundaries)")
        .def("get_density_field_full", &FluidSimulation::get_density_field_full,
             "Get full density field including boundaries as numpy array ((N+2) x (N+2) x 3)")
        .def("get_velocity_field_full", &FluidSimulation::get_velocity_field_full,
             "Get full velocity field including boundaries as numpy array ((N+2) x (N+2) x 2)")
        .def("reset", &FluidSimulation::reset, "Reset simulation to initial state")
        .def_property_readonly("grid_size", &FluidSimulation::get_grid_size)
        .def_property_readonly("viscosity", &FluidSimulation::get_viscosity)
        .def_property_readonly("diffusion", &FluidSimulation::get_diffusion)
        .def_property_readonly("timestep", &FluidSimulation::get_timestep);
}
