# How the system pictures are made

Each picture is a ray-traced view of one candidate from Table 5 of the paper at periastron, its closest approach to the host.

* Orbit: separation at periastron a(1 - e) from Kepler's third law, a^3 = (M_host + M_comp) P^2 (AU, solar masses, years), with the paper's P, e and masses.
* Host star: temperature and radius from its mass (main-sequence relation for dwarfs), blackbody colour (CIE 1931 colour matching),
  linear limb darkening stronger in blue than in red (u = 0.62, 0.74, 0.86 for red, green, blue).
* Companion: a sphere lit by the host (Lambert reflection with the host's true angular size and brightness), plus its own glow
  when it is hot enough to shine in visible light (the star companion, 2,600 K).
* Background: the real sky at the system's position from Gaia DR3 (each star its G magnitude and BP-RP colour,
  fainter stars as summed light). Camera axes: looking from Earth's direction towards the system, Galactic north up.

Assumed, not measured: companion radius and temperature (1.1 Jupiter radii and Jupiter-like cloud colour for the planet;
0.92 Jupiter radii, 450 K and a dark surface for the brown dwarf; 0.97 Jupiter radii and 2,600 K for the star),
and the camera position. The background stars are exposed separately (about 10^4 times longer than the bright
bodies), as in a composite photograph; in a single exposure they would be invisible next to the host star.

```
./make_all.sh
```
Python 3 with numpy, pandas, healpy, requests and Pillow. This work has made use of data from the European Space Agency mission Gaia, processed by the Gaia DPAC.
