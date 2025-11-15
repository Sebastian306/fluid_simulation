# Fluid Simulation

Implementacja stabilnej symulacji płynów oparta na metodzie Jos Stama opisanej w artykule "Real-Time Fluid Dynamics for Games" (GDC 2003).

## Opis

Ta implementacja zawiera:
- **Solver densities**: symulacja ruchu gęstości (np. dymu) przez pole prędkości
- **Solver prędkości**: symulacja pola prędkości płynu zgodnie z równaniami Naviera-Stokesa
- **Python bindings**: możliwość użycia z poziomu Pythona przez pybind11

## Metoda

Implementacja wykorzystuje następujące techniki opisane w artykule Stama:

1. **Add Source**: dodawanie źródeł gęstości/sił do symulacji
2. **Diffuse**: dyfuzja z użyciem relaksacji Gaussa-Seidela (stabilna metoda)
3. **Advect**: transport przez pole prędkości z użyciem metody semi-Lagrangian (śledzenie wstecz)
4. **Project**: projekcja pola prędkości na przestrzeń pól beźródelnych (divergence-free)

## Kompilacja

### Opcja 1: CMake

```bash
mkdir build
cd build
cmake ..
cmake --build .
```

### Opcja 2: setup.py

```bash
pip install pybind11
python setup.py build_ext --inplace
```

## Użycie w Pythonie

```python
import fluid_simulation
import numpy as np

# Utwórz symulację 64x64
sim = fluid_simulation.FluidSimulation(
    grid_size=64,
    viscosity=0.0001,   # lepkość płynu
    diffusion=0.0001,   # współczynnik dyfuzji
    timestep=0.1        # krok czasowy
)

# Dodaj gęstość w punkcie (32, 32)
sim.add_density(32, 32, 100.0)

# Dodaj siłę prędkości
sim.add_velocity(32, 32, 10.0, 20.0)

# Wykonaj krok symulacji
sim.step()

# Pobierz pole gęstości jako numpy array
density = sim.get_density_field()

# Pobierz pole prędkości jako numpy array (shape: N x N x 2)
velocity = sim.get_velocity_field()

# Zresetuj symulację
sim.reset()
```

## Przykład

Zobacz `example.py` dla pełnego przykładu wizualizacji z użyciem matplotlib.

```bash
python example.py
```

## Struktura kodu

- `simulation.h`: deklaracja klasy FluidSimulation
- `simulation.cpp`: implementacja solvera i bindingów Python
- `CMakeLists.txt`: konfiguracja CMake
- `setup.py`: skrypt instalacyjny Python
- `example.py`: przykład użycia

## Bibliografia

Jos Stam. "Real-Time Fluid Dynamics for Games". Proceedings of the Game Developer Conference, March 2003.
