from setuptools import setup, Extension
from pybind11.setup_helpers import Pybind11Extension, build_ext

ext_modules = [
    Pybind11Extension(
        "fluid_simulation",
        ["simulation.cpp", "simulation_interface.cpp", "bindings.cpp"],
        cxx_std=17,
    ),
]

setup(
    name="fluid_simulation",
    version="1.0.0",
    author="Sebastian Marczak",
    description="Stable fluid simulation based on Jos Stam's method",
    ext_modules=ext_modules,
    cmdclass={"build_ext": build_ext},
    zip_safe=False,
    python_requires=">=3.7",
)
