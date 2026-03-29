# 2D Potts Model Simulator

An interactive real-time simulation of the **q-state Potts model** on a 2D
square lattice, written in C with SDL2 rendering.  The Potts model is a direct
generalisation of the Ising model: each spin can be in one of q states instead
of two.  The key physics payoff is that you can tune the **order of the phase
transition** simply by changing q — second order for q ≤ 4, first order for
q ≥ 5 — and watch the difference on screen.

## Physics background

### Hamiltonian

```
H = -J Σ δ(sᵢ, sⱼ)     sᵢ ∈ {0, 1, ..., q-1}
```

The sum runs over nearest-neighbour pairs on the square lattice with periodic
boundary conditions.  Two aligned neighbours contribute −J to the energy;
two misaligned neighbours contribute nothing.  For q = 2 this reduces to the
Ising model up to a constant and a rescaling of J.

Units: J = k_B = 1 throughout.  Temperature is in units of J/k_B.

### Critical temperatures (exact, 2D square lattice)

```
k_B T_c = J / ln(1 + √q)
```

| q | T_c    | Transition order        |
|---|--------|-------------------------|
| 2 | 2.2692 | 2nd order (Ising/Onsager) |
| 3 | 0.9950 | 2nd order               |
| 4 | 0.9102 | 2nd order (marginal)    |
| 5 | 0.8514 | **1st order**           |
| 6 | 0.8099 | 1st order               |
| 9 | 0.7313 | 1st order               |

### Order parameter

The standard Potts order parameter is:

```
φ = (q · n_max/N − 1) / (q − 1)
```

where n_max is the population of the most-occupied state.  φ = 1 in a fully
ordered state (all spins aligned), φ = 0 in a fully disordered state (each
state equally populated).  The panel plots φ, its mean ⟨φ⟩, susceptibility χ,
and specific heat C_v in real time.

### What to look for

**Second order (q ≤ 4):** the order parameter melts continuously to zero as T
approaches T_c from below.  At T_c itself, the correlation length diverges and
the lattice shows fractal, scale-free domain structure — neither ordered nor
disordered.  The susceptibility χ peaks sharply at T_c.

**First order (q ≥ 5):** the order parameter jumps discontinuously at T_c.
You can watch the system nucleate droplets of the new phase and coarsen; near
T_c the two phases coexist and the latent heat shows up as a sharp spike in C_v.
The transition is abrupt rather than critical.

### Monte Carlo algorithms

**Metropolis** (default): single spin-flip updates.  Proposes a new state
s′ ≠ s chosen uniformly from the remaining q − 1 states; accepts with
probability min(1, exp(−ΔE/T)).  Suffers from critical slowing-down near T_c
as the correlation length diverges.

**Wolff cluster** (W key): grows a cluster of same-state spins from a random
seed using the bond probability p = 1 − exp(−J/T), then flips the entire
cluster to a new state.  Dramatically reduces critical slowing-down and gives
much better equilibration near T_c.  Recommended for studying critical
phenomena.

## Dependencies

- **GCC** with C17 support
- **SDL2** — rendering and event handling
- **SDL2_ttf** — panel text rendering
- **libm** — standard math library
- **ffmpeg** (optional) — only needed for video recording (`V` key)

### Installing dependencies

**Ubuntu / Debian**
```bash
sudo apt install gcc libsdl2-dev libsdl2-ttf-dev
```

**Arch Linux**
```bash
sudo pacman -S gcc sdl2 sdl2_ttf
```

**macOS (Homebrew)**
```bash
brew install sdl2 sdl2_ttf
```

## Building

```bash
make
```

Or directly:

```bash
gcc -O3 -std=c17 potts.c -o potts \
    $(pkg-config --cflags --libs sdl2 SDL2_ttf) -lm
```

On macOS the Makefile automatically appends `-framework Cocoa`.

If no system font is found at startup, set the `ISING_FONT` environment
variable to any TTF font path:

```bash
ISING_FONT=/usr/share/fonts/TTF/DejaVuSans.ttf ./potts
```

## Controls

| Key | Action |
|-----|--------|
| `↑` / `↓` or `T` | Raise / lower temperature |
| Scroll wheel | Raise / lower temperature |
| `+` / `-` | More / fewer sweeps per frame |
| `[` / `]` | Decrease / increase q (2–9) |
| `P` | Cycle colour palette (blue → green → amber → red → violet → cyan) |
| `W` | Toggle Wolff cluster / Metropolis algorithm |
| `H` | Hot start (random state) |
| `C` | Cold start (all spins in state 0) |
| `R` | Reset measurement accumulators |
| `V` | Start / stop MP4 recording via ffmpeg |
| `Q` / `Esc` | Quit |

The temperature slider in the panel spans 0 to 2·T_c, with T_c marked by an
orange tick.  Changing q re-centres the slider range and clamps the current
temperature to the new 2·T_c if necessary.

## Suggested experiments

**Observe the transition order change.** Start at q = 3, set T just above T_c,
and slowly cool.  Domains grow gradually — continuous transition.  Now press `]`
to reach q = 5 and repeat.  The transition is visibly more abrupt; you can
often catch the system flickering between phases near T_c.

**Critical slowing-down.** At q = 2 or 3, park at T_c with Metropolis.  Note
how slowly the domain structure evolves.  Press `W` to switch to Wolff — the
lattice decorrelates dramatically faster.

**Nucleation at first order.** With q ≥ 5, cold-start (`C`) and heat slowly
through T_c.  Watch droplets of the disordered phase nucleate and grow before
the ordered phase collapses.

**Symmetry breaking.** Cold-start always initialises to state 0 (the darkest
shade).  Hot-start and cool slowly — the system has to spontaneously pick one
of the q equivalent ordered states.  With the monochrome palette you can see
which state wins by the final brightness of the lattice.

## Implementation notes

- Lattice size: 512 × 512 spins (L defined at compile time, change to taste).
- The pixel buffer is uploaded to a GPU texture each frame via
  `SDL_UpdateTexture`; one byte per spin maps directly to a precomputed BGRA
  colour.
- The Boltzmann acceptance table is indexed by ΔE/J ∈ {−4, …, +4}, avoiding
  `exp()` calls in the inner loop.
- The Wolff cluster BFS uses a generation counter instead of `memset` to mark
  visited spins, keeping the per-step overhead O(cluster size) rather than O(N).
- Statistics (χ, C_v) are computed from running accumulators; accumulators reset
  on any temperature or q change to avoid mixing equilibration transients with
  equilibrium measurements.
