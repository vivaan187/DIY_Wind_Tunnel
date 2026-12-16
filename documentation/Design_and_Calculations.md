# Wind Tunnel Design & Aerodynamic Calculations

## Table of Contents
- [1. System Architecture & Baseline Operating Conditions](#1-system-architecture--baseline-operating-conditions)
- [2. Aerodynamic & Flow-Quality Calculations](#2-aerodynamic--flow-quality-calculations)
  - [2.1 Reynolds Number ($Re$)](#21-reynolds-number-re)
  - [2.2 Strouhal Number ($St$) & Vortex Shedding](#22-strouhal-number-st--vortex-shedding)
  - [2.3 Screen & Honeycomb Open Area Ratios ($\beta$)](#23-screen--honeycomb-open-area-ratios-beta)
  - [2.4 Flow Uniformity & Turbulence Intensity ($I$)](#24-flow-uniformity--turbulence-intensity-i)
- [3. Geometric Design Decisions](#3-geometric-design-decisions)
  - [3.1 Contraction Ratio ($CR$)](#31-contraction-ratio-cr)
  - [3.2 Model Blockage ($B$)](#32-model-blockage-b)
  - [3.3 Diffuser Expansion ($\theta = 5^\circ$)](#33-diffuser-expansion-theta--5circ)
  - [3.4 Fan-to-Test-Section & Fan-to-Inlet Area Ratios](#34-fan-to-test-section--fan-to-inlet-area-ratios)
- [4. Detailed Component Design](#4-detailed-component-design)
  - [4.1 Contraction Cone — Bell–Mehta 5th-Order Polynomial](#41-contraction-cone--bellmehta-5th-order-polynomial)
  - [4.2 Flow Straightening System](#42-flow-straightening-system)
  - [4.3 Test Section](#43-test-section)
  - [4.4 Diffuser](#44-diffuser)
- [5. References](#5-references)

---

## 1. System Architecture & Baseline Operating Conditions

From the outset, the tunnel is planned as an **open-circuit blower (positive-pressure) wind tunnel**, positioning the drive fan openly upstream of the contraction inlet to push air through the tunnel rather than drawing air from the exhaust. Selecting a push-driven architecture with an unshrouded intake fan satisfies both aerodynamic and budget constraints:

* **Positive Gauge Pressure in the Test Section:** Operating the test section slightly above atmospheric pressure ensures that any minor seam gaps around the $20\text{ cm} \times 20\text{ cm}$ openable viewing window or sensor ports will vent outward rather than drawing unconditioned room air inward into the boundary layer.
* **Upstream Conditioning of Fan Swirl:** Because an axial fan imparts rotational swirl and blade-wake turbulence directly into its discharge stream, placing the fan at the intake allows the inlet mesh, the contraction cone, and the outlet honeycomb assembly to condition and straighten the flow before it reaches the test model.
* **Open-Fan Cost Efficiency:** Mounting the fan openly in front of the inlet avoids the need to fabricate a custom square-to-round transition duct within the ¥20,000 budget, while allowing the expanding free jet to entrain surrounding ambient air across the inlet screen and preventing back-pressure stall on the blades.

All aerodynamic calculations assume standard sea-level air at $20^\circ\text{C}$ and $1\text{ atm}$:
* Air density: $\rho = 1.204\text{ kg/m}^3$
* Dynamic viscosity: $\mu = 1.825 \times 10^{-5}\text{ Pa}\cdot\text{s}$
* Kinematic viscosity: $\nu = \frac{\mu}{\rho} = 1.516 \times 10^{-5}\text{ m}^2/\text{s}$

The drive unit to be used is a **KODEN CFF432TPA** industrial tripod fan ($50\text{ Hz}$, $100\text{ V}$, $62\text{ W}$) with a blade diameter of $D_{\text{fan}} = 0.435\text{ m}$, a nominal free-air discharge speed of $\approx 4.5\text{ m/s}$, and a rated volumetric flow rate of $Q = 123\text{ m}^3/\text{min}$:

$$Q = \frac{123\text{ m}^3/\text{min}}{60\text{ s/min}} = 2.05\text{ m}^3/\text{s}$$

With a square contraction inlet of side length $W_i = 1.11\text{ m}$ ($1109.95\text{ mm}$ exact from the polynomial boundary, where $H_i = \frac{40\sqrt{770}}{2} \approx 554.98\text{ mm}$) and a square contraction outlet / test section of side length $W_o = 0.44\text{ m}$ ($440\text{ mm}$, $H_o = 220\text{ mm}$), the cross-sectional areas are:

$$A_i = W_i^2 = (1.11\text{ m})^2 = 1.2321\text{ m}^2$$

$$A_{\text{ts}} = A_o = W_o^2 = (0.44\text{ m})^2 = 0.1936\text{ m}^2$$

Applying the incompressible continuity equation ($Q = A \cdot U$) yields the theoretical upper-bound (zero-spillage, lossless) mean airspeeds at the inlet and test section:

$$U_i = \frac{Q}{A_i} = \frac{2.05\text{ m}^3/\text{s}}{1.2321\text{ m}^2} \approx 1.66\text{ m/s}$$

$$U_{\text{ts}} = \frac{Q}{A_{\text{ts}}} = \frac{2.05\text{ m}^3/\text{s}}{0.1936\text{ m}^2} \approx 10.59\text{ m/s}$$

> **Target Reconciliation:** While the initial project target aimed for $15\text{ m/s}$, the ¥20,000 budget caps the drive unit at $Q = 2.05\text{ m}^3/\text{s}$. Under ideal continuity, the $0.44\text{ m} \times 0.44\text{ m}$ test section sets a theoretical maximum airspeed of $10.59\text{ m/s}$; in operation, open-inlet spillage around the unshrouded fan and pressure drops across the mesh and honeycomb will place the realized test-section speed below this theoretical ceiling.

---

## 2. Aerodynamic & Flow-Quality Calculations

### 2.1 Reynolds Number ($Re$)

The Reynolds number characterizes the ratio of inertial forces to viscous forces:

$$Re = \frac{U L}{\nu}$$

For a square duct of side $W$, the hydraulic diameter is $D_h = \frac{4A}{P} = \frac{4W^2}{4W} = W$. Evaluating $Re$ across the tunnel's primary length scales at the reference speed $U_{\text{ts}} = 10.59\text{ m/s}$:

1. **Test Section Duct ($D_{h,\text{ts}} = 0.44\text{ m}$):**
   $$Re_{D_h} = \frac{U_{\text{ts}} D_{h,\text{ts}}}{\nu} = \frac{10.59 \times 0.44}{1.516 \times 10^{-5}} \approx 3.07 \times 10^5$$

2. **Test-Section Wall Boundary Layer ($L_{\text{ts}} = 0.50\text{ m}$):**
   $$Re_{x,\text{ts}} = \frac{U_{\text{ts}} L_{\text{ts}}}{\nu} = \frac{10.59 \times 0.50}{1.516 \times 10^{-5}} \approx 3.49 \times 10^5$$
   Because $Re_{x,\text{ts}} \approx 3.49 \times 10^5$ remains below the flat-plate laminar-to-turbulent transition threshold ($Re_{x,\text{crit}} \approx 5 \times 10^5$), keeping the test section compact at $50\text{ cm}$ will prevent the wall boundary layers from naturally tripping into full turbulence before reaching the diffuser, supporting the laminar-flow benchmark.

3. **Representative Test Model ($c = 0.20\text{ m}$ chord):**
   $$Re_c = \frac{U_{\text{ts}} c}{\nu} = \frac{10.59 \times 0.20}{1.516 \times 10^{-5}} \approx 1.40 \times 10^5$$
   This places the tunnel in the low-Reynolds-number subsonic regime ($10^5$ order of magnitude), representative of small UAV airfoils and educational aerodynamic models.

4. **Honeycomb Straw Cell ($d_{\text{cell}} = 0.012\text{ m}$ at the contraction outlet):**
   $$Re_{\text{cell}} = \frac{U_{\text{ts}} d_{\text{cell}}}{\nu} = \frac{10.59 \times 0.012}{1.516 \times 10^{-5}} \approx 8.38 \times 10^3$$
   Because $Re_{\text{cell}} > 2,300$, flow inside the straws at the contraction outlet will be transitional-to-turbulent; however, in a blower-driven tunnel where the upstream fan introduces bulk swirl, positioning the honeycomb directly at the contraction exit is necessary to strip out rotational cross-flow immediately prior to the test section.

---

### 2.2 Strouhal Number ($St$) & Vortex Shedding

The Strouhal number governs periodic vortex shedding frequencies behind bluff bodies, mounting struts, and mesh wires:

$$St = \frac{f L}{U} \implies f = \frac{St \cdot U}{L}$$

For circular cylinders in the subcritical regime ($300 < Re < 2 \times 10^5$), $St \approx 0.20$:

* **Test Model / Bluff Body ($L = 0.10\text{ m}$ to $0.20\text{ m}$ at $U_{\text{ts}} = 10.59\text{ m/s}$):**
  $$f_{\text{model}} = \frac{0.20 \times 10.59}{0.10} \approx 21.2\text{ Hz} \quad (\text{or } 10.6\text{ Hz for } L = 0.20\text{ m})$$
  *Design implication:* Model mounts and force-balance linkages must be built rigidly enough to avoid structural resonance in the $10\text{--}25\text{ Hz}$ band, and data-acquisition sampling rates will need to exceed $50\text{ Hz}$ to satisfy the Nyquist criterion without aliasing.

* **Inlet Mesh Wire** (assuming standard $d_w \approx 0.4\text{ mm}$ wire at $U_i = 1.66\text{ m/s}$):
  $$Re_w = \frac{1.66 \times 4 \times 10^{-4}}{1.516 \times 10^{-5}} \approx 43.8$$
  This sits near the onset of von Kármán vortex shedding ($Re_{\text{crit}} \approx 40\text{--}47$), so the inlet mesh will introduce minimal wake oscillation. Any shed micro-eddies ($St \approx 0.12 \implies f_w \approx 498\text{ Hz}$) are high-frequency and will dissipate rapidly through the contraction cone.

---

### 2.3 Screen & Honeycomb Open Area Ratios ($\beta$)

The open area ratio $\beta$ (ratio of open flow area to total frontal area) governs both pressure drop and downstream flow stability.

#### Wire Mesh ($w = 2.0\text{ mm}$ square opening)
For a square mesh with clear aperture $w$ and wire diameter $d_w$ (pitch $M = w + d_w$):

$$\beta_{\text{mesh}} = \left(\frac{w}{w + d_w}\right)^2$$

Assuming a standard hardware mesh filament diameter of $d_w = 0.4\text{ mm}$:

$$\beta_{\text{mesh}} = \left(\frac{2.0}{2.0 + 0.4}\right)^2 = \left(\frac{2.0}{2.4}\right)^2 = 0.694 \quad (69.4\%)$$

* **Inlet Open Area:** $A_{\text{open, inlet}} = 0.694 \times 1.2321\text{ m}^2 = 0.855\text{ m}^2$.
* **Stability Check:** Mehta & Bradshaw (1979) identify $\beta_{\text{screen}} \ge 0.57$ ($57\%$) as the lower threshold to prevent jet coalescence and flow instability downstream of a screen. At $69.4\%$, the $2\text{ mm}$ mesh satisfies this criterion comfortably.

#### Honeycomb ($D_o = 12.0\text{ mm}$ diameter straws)
For hexagonally close-packed circular straws (packing density $\eta_{\text{pack}} = \frac{\pi}{2\sqrt{3}} \approx 0.9069$) with outer diameter $D_o = 12.0\text{ mm}$ and typical wall thickness $t \approx 0.25\text{ mm}$ ($D_i = D_o - 2t = 11.5\text{ mm}$):

* **Counting straw interiors only** (interstitial gaps sealed by adhesive):
  $$\beta_{\text{hc, sealed}} = \eta_{\text{pack}} \left(\frac{D_i}{D_o}\right)^2 = 0.9069 \left(\frac{11.5}{12.0}\right)^2 = 0.833 \quad (83.3\%)$$

* **With open interstitial gaps** (unsealed):
  $$\beta_{\text{hc, unsealed}} = 1 - \eta_{\text{pack}}\left[1 - \left(\frac{D_i}{D_o}\right)^2\right] = 1 - 0.9069\left[1 - \left(\frac{11.5}{12.0}\right)^2\right] = 0.926 \quad (92.6\%)$$

Both configurations exceed the standard $\beta_{\text{hc}} \ge 0.80$ ($80\%$) guideline for low-loss flow straightening.

#### Composite Outlet Assembly ($22\text{ cm} \times 22\text{ cm}$ Honeycomb + Surrounding Mesh)
At the $44\text{ cm} \times 44\text{ cm}$ ($0.1936\text{ m}^2$) contraction outlet, the central $22\text{ cm} \times 22\text{ cm}$ honeycomb will occupy $A_{\text{hc}} = 0.0484\text{ m}^2$ ($25\%$ of the cross-section), while the surrounding $2\text{ mm}$ mesh will occupy $A_{\text{surr}} = 0.1452\text{ m}^2$ ($75\%$):

$$\beta_{\text{outlet, eff}} = \frac{A_{\text{hc}}}{A_o}\beta_{\text{hc}} + \frac{A_{\text{surr}}}{A_o}\beta_{\text{mesh}} = (0.25)(0.833) + (0.75)(0.694) \approx 0.729 \quad (72.9\%)$$

Because $\beta_{\text{hc}} > \beta_{\text{mesh}}$, the central $22\text{ cm} \times 22\text{ cm}$ core will present lower flow resistance than the outer perimeter, naturally biasing aligned flow into the central testing zone.

---

### 2.4 Flow Uniformity & Turbulence Intensity ($I$)

Turbulence intensity is defined as the ratio of root-mean-square velocity fluctuations to the mean flow velocity:

$$
I = \frac{u'}{U}, \qquad u' = \sqrt{\frac{1}{3}\left((u'_x)^2 + (u'_y)^2 + (u'_z)^2\right)}
$$

Applying Prandtl's rapid-distortion approximation across a contraction of nominal ratio $`CR = 6.25`$:

1. Mean Velocity Non-Uniformity Compression (from constant total pressure along streamlines):

   $$
   \left(\frac{\Delta U}{U}\right)_{\text{out}} = \frac{1}{CR^2}\left(\frac{\Delta U}{U}\right)_{\text{in}} = \frac{1}{6.25^2}\left(\frac{\Delta U}{U}\right)_{\text{in}} \approx 0.0256\left(\frac{\Delta U}{U}\right)_{\text{in}}
   $$

   For example, a $`20\%`$ velocity non-uniformity entering the contraction will theoretically be compressed to $`\approx 0.51\%`$ at the contraction exit.

2. Turbulence Intensity Attenuation:
   - Streamwise component:

     $$
     \frac{(u'_x/U)_{\text{out}}}{(u'_x/U)_{\text{in}}} \approx \frac{1}{CR^2} \approx 0.026 \quad (\sim 97\%\text{ theoretical reduction})
     $$

   - Transverse (lateral) components:

     $$
     \frac{(u'_y/U)_{\text{out}}}{(u'_y/U)_{\text{in}}} \approx \frac{1}{\sqrt{CR}} = \frac{1}{2.5} = 0.40 \quad (60\%\text{ reduction})
     $$

Because the open blower fan will discharge directly toward the inlet screen with higher initial swirl and wake fluctuations ($`I_{\text{in}} \approx 5\%`$) than quiescent room air, the combined action of the $`2\text{ mm}`$ inlet screen, the contraction cone, and the outlet honeycomb will damp lateral and rotational fluctuations. Allowing $`5\text{--}10`$ straw diameters ($`6\text{--}12\text{ cm}`$) downstream of the honeycomb for cell-wall micro-wakes to decay, the turbulence intensity at the central test station is projected to fall within $`1.5\%`$ (to be verified experimentally once constructed).

---

## 3. Geometric Design Decisions

To fit within the strict $1.60\text{ m}$ school lab-table constraint, the tunnel's axial length budget is allocated across the three primary sections as follows:

| Section | Axial Length ($L$) | Inlet Cross-Section | Outlet Cross-Section | Key Governing Parameter |
| :--- | :---: | :---: | :---: | :--- |
| **Contraction Cone** | $\approx 0.494\text{ m}$ ($493.93\text{ mm}$ exact) | $1.11\text{ m} \times 1.11\text{ m}$ | $0.44\text{ m} \times 0.44\text{ m}$ | Bell–Mehta 5th-order polynomial ($L_c = 0.89 H_i$); $CR = 6.25$ (exact $6.36$) |
| **Test Section** | $0.50\text{ m}$ ($50\text{ cm}$) | $0.44\text{ m} \times 0.44\text{ m}$ | $0.44\text{ m} \times 0.44\text{ m}$ | $20\text{ cm} \times 20\text{ cm}$ access window; $B \le 15\%$ |
| **Diffuser** | $0.40\text{ m}$ ($40\text{ cm}$) | $0.44\text{ m} \times 0.44\text{ m}$ | $0.51\text{ m} \times 0.51\text{ m}$ | $\theta = 5^\circ$ half-angle expansion ($AR_d = 1.34$) |
| **Total Ductwork** | **$1.394\text{ m}$ ($\approx 1.40\text{ m}$)** | — | — | Leaves $\approx 0.20\text{ m}$ standoff on the $1.60\text{ m}$ lab table for the upstream fan |

> *Refer to `CAD_Designs/` for the complete 3D assembly model and orthographic drawings of the tunnel layout.*  
> *[Photograph of the fully assembled wind tunnel positioned on the physics lab table is provided in `Images/`.]*

### 3.1 Contraction Ratio ($CR$)
The target contraction ratio is set to $CR = 6.25$ (linear ratio $\sqrt{6.25} = 2.5$). Using an exact inlet half-width of $H_i = \frac{40\sqrt{770}}{2} \approx 554.98\text{ mm}$ ($W_i \approx 1.11\text{ m}$) and an outlet half-width of $H_o = 220\text{ mm}$ ($W_o = 0.44\text{ m}$) yields:

$$CR_{\text{exact}} = \frac{A_i}{A_o} = \frac{(40\sqrt{770})^2}{440^2} = \frac{1,232,000\text{ mm}^2}{193,600\text{ mm}^2} = \frac{70}{11} \approx 6.364$$

This sits squarely within the $6 \le CR \le 10$ range recommended by Bell & Mehta (1988) for small low-speed wind tunnels ($A_{\text{ts}} < 0.5\text{ m}^2$, $U < 40\text{ m/s}$), providing strong suppression of fan-induced velocity non-uniformities within the physical height and cost limits of the lab bench.

### 3.2 Model Blockage ($B$)
Model blockage is the ratio of the test model's maximum frontal projected area to the test-section cross-sectional area:

$$B = \frac{A_{\text{model}}}{A_{\text{ts}}}$$

Tightening the initial $0.5$ ($50\%$) benchmark to **$B_{\max} = 15\%$** will prevent severe wall-interference acceleration and wake distortion. For $A_{\text{ts}} = 1,936\text{ cm}^2$:

$$A_{\text{model, max}} = 0.15 \times 1,936\text{ cm}^2 = 290.4\text{ cm}^2$$

For example, a $20\text{ cm}$ span wing section with a $4\text{ cm}$ projected thickness presents $A_{\text{model}} = 80\text{ cm}^2$ ($B = 4.1\%$), staying well below the $15\%$ limit.

### 3.3 Diffuser Expansion ($\theta = 5^\circ$)
In a blower-driven tunnel exhausting openly to the room, the diffuser will decelerate the exit stream to recover static pressure prior to atmospheric discharge, lowering the static pressure drop the upstream fan must overcome. To prevent boundary-layer separation under the adverse pressure gradient, the wall half-angle is set to the standard upper limit of $\theta = 5^\circ$ (total included angle $2\theta = 10^\circ$).

Over a compact length of $L_d = 0.40\text{ m}$ at $\theta = 5^\circ$ per wall:

$$W_{\text{exit}} = W_o + 2 L_d \tan(5^\circ) = 0.44 + 2(0.40)(0.08749) = 0.510\text{ m} \quad (51.0\text{ cm})$$

$$A_{\text{exit}} = (0.510\text{ m})^2 = 0.2601\text{ m}^2$$

$$AR_d = \frac{A_{\text{exit}}}{A_{\text{ts}}} = \frac{0.2601}{0.1936} = 1.343$$

The ideal static pressure recovery coefficient of this diffuser is:

$$C_{p,\text{ideal}} = 1 - \frac{1}{AR_d^2} = 1 - \frac{1}{1.343^2} \approx 0.446 \quad (44.6\%)$$

### 3.4 Fan-to-Test-Section & Fan-to-Inlet Area Ratios
With the KODEN CFF432TPA's blade diameter $D_{\text{fan}} = 0.435\text{ m}$:

$$A_{\text{fan}} = \pi \left(\frac{D_{\text{fan}}}{2}\right)^2 = \pi (0.2175\text{ m})^2 = 0.1486\text{ m}^2$$

$$\frac{A_{\text{fan}}}{A_{\text{ts}}} = \frac{0.1486}{0.1936} = 0.768, \qquad \frac{A_{\text{fan}}}{A_i} = \frac{0.1486}{1.2321} = 0.121$$

Because the fan will be operated unshrouded in front of the $1.11\text{ m} \times 1.11\text{ m}$ inlet due to cost constraints, positioning the fan at a tuned axial standoff upstream of the inlet screen allows its diverging circular jet ($D_{\text{fan}} = 0.435\text{ m}$) to spread and entrain ambient air across the larger inlet face without incurring the fabrication cost of a sealed transition duct.

---

## 4. Detailed Component Design

### 4.1 Contraction Cone — Bell–Mehta 5th-Order Polynomial

Following Bell & Mehta's NASA study (*Contraction Design for Small Low-Speed Wind Tunnels*, NASA-CR-177488, 1988), the contraction wall profile uses a 5th-order polynomial. Defining the normalized axial coordinate $\xi = \frac{x}{L_c} \in [0, 1]$, the wall half-width $h(x)$ (in $\text{mm}$) from the tunnel centerline is:

$$h(x) = H_i - (H_i - H_o)\left(6\left(\frac{x}{L_c}\right)^5 - 15\left(\frac{x}{L_c}\right)^4 + 10\left(\frac{x}{L_c}\right)^3\right)$$

From the geometric parameterization (in millimeters):
* **Inlet Half-Width:** $H_i = \frac{40\sqrt{770}}{2} \approx 554.9775\text{ mm}$ (Full inlet width $W_i = 40\sqrt{770} \approx 1109.95\text{ mm} \approx 1.11\text{ m}$)
* **Outlet Half-Width:** $H_o = 220\text{ mm}$ (Full outlet width $W_o = 440\text{ mm} = 0.44\text{ m}$)
* **Contraction Length:** $L_c = 0.89 \cdot H_i = \frac{40\sqrt{770}}{2} \cdot 0.89 \approx 493.9299546\text{ mm}$ ($\approx 49.4\text{ cm}$)

#### 3D Bounding Surface Equations (in $\text{mm}$, for $0 \le x \le 493.9299546$)

The four bounding walls of the square-cross-section contraction cone (top wall $+y$, bottom wall $-y$, right wall $+z$, and left wall $-z$) are defined in 3D Cartesian space as:

* **Top Wall ($+y$):**
  $$y = \left(\frac{40\sqrt{770}}{2}\right)-\left(\left(\frac{40\sqrt{770}}{2}\right)-220\right)\left(6\left(\frac{x}{\left(\frac{40\sqrt{770}}{2}\cdot0.89\right)}\right)^{5}-15\left(\frac{x}{\left(\frac{40\sqrt{770}}{2}\cdot0.89\right)}\right)^{4}+10\left(\frac{x}{\left(\frac{40\sqrt{770}}{2}\cdot0.89\right)}\right)^{3}\right)$$
  subject to $0 \le x \le 493.9299546$ and $-h(x) \le z \le h(x)$.

* **Bottom Wall ($-y$):**
  $$y = -\left(\left(\frac{40\sqrt{770}}{2}\right)-\left(\left(\frac{40\sqrt{770}}{2}\right)-220\right)\left(6\left(\frac{x}{\left(\frac{40\sqrt{770}}{2}\cdot0.89\right)}\right)^{5}-15\left(\frac{x}{\left(\frac{40\sqrt{770}}{2}\cdot0.89\right)}\right)^{4}+10\left(\frac{x}{\left(\frac{40\sqrt{770}}{2}\cdot0.89\right)}\right)^{3}\right)\right)$$
  subject to $0 \le x \le 493.9299546$ and $-h(x) \le z \le h(x)$.

* **Right Wall ($+z$):**
  $$z = \left(\frac{40\sqrt{770}}{2}\right)-\left(\left(\frac{40\sqrt{770}}{2}\right)-220\right)\left(6\left(\frac{x}{\left(\frac{40\sqrt{770}}{2}\cdot0.89\right)}\right)^{5}-15\left(\frac{x}{\left(\frac{40\sqrt{770}}{2}\cdot0.89\right)}\right)^{4}+10\left(\frac{x}{\left(\frac{40\sqrt{770}}{2}\cdot0.89\right)}\right)^{3}\right)$$
  subject to $0 \le x \le 493.9299546$ and $-h(x) \le y \le h(x)$.

* **Left Wall ($-z$):**
 $$
z = -\left(\left(\frac{40\sqrt{770}}{2}\right) - \left(\frac{40\sqrt{770}}{2}\cdot 0.89\right)\dots\right) \implies z = -h(x)
$$

(Full explicit form matching $`+z`$ negated across $`0 \le x \le 493.9299546`$ and $`-h(x) \le y \le h(x)`$).

The polynomial $P(\xi) = 6\xi^5 - 15\xi^4 + 10\xi^3$ enforces zero slope and zero curvature at both ends:

$$P'(0) = P'(1) = 0, \qquad P''(0) = P''(1) = 0$$

Zero end-curvature minimizes adverse pressure gradients near the inlet and exit, suppressing Görtler vortex formation and boundary-layer separation along the curved panels.

#### Contraction Wall Profile Coordinates ($L_c = 493.93\text{ mm}$)

| $\xi = x/L_c$ | Axial Position $x$ (mm) | $P(\xi)$ | Half-Width $h(x)$ (mm) | Full Duct Width $W(x)$ (mm) |
| :---: | :---: | :---: | :---: | :---: |
| $0.0$ | $0.00$ | $0.0000$ | $554.98$ | $1109.95$ |
| $0.2$ | $98.79$ | $0.0579$ | $535.58$ | $1071.16$ |
| $0.4$ | $197.57$ | $0.3174$ | $448.67$ | $897.34$ |
| $0.5$ | $246.96$ | $0.5000$ | $387.49$ | $774.98$ |
| $0.6$ | $296.36$ | $0.6826$ | $326.31$ | $652.62$ |
| $0.8$ | $395.14$ | $0.9421$ | $239.40$ | $478.80$ |
| $1.0$ | $493.93$ | $1.0000$ | $220.00$ | $440.00$ |

> *Refer to `CAD_Designs/` for the 3D surface plot and lofted CAD model of the Bell–Mehta contraction cone.*  
> *[Photographs of the constructed contraction cone frame and curved wall panels are provided in `Images/`.]*

---

### 4.2 Flow Straightening System

Because space ($1.60\text{ m}$) and budget (¥20,000) rule out a separate settling chamber, flow conditioning will be integrated directly at the contraction boundaries to tame the incoming fan jet:

1. **Inlet Screen ($1.11\text{ m} \times 1.11\text{ m}$):** A single layer of $2\text{ mm}$ square mesh ($\beta = 69.4\%$) will span the contraction inlet. Placed in the lowest-velocity region ($U_i \approx 1.66\text{ m/s}$), it minimizes pressure loss ($\Delta P \propto U^2$) while breaking up large-scale eddies and smoothing the velocity profile of the incoming fan jet before acceleration.
2. **Outlet Honeycomb & Surrounding Mesh ($0.44\text{ m} \times 0.44\text{ m}$):** A $22\text{ cm} \times 22\text{ cm}$ array of $12\text{ mm}$ diameter straws ($\beta \approx 83.3\%\text{--}92.6\%$) will be centered at the contraction exit to eliminate residual fan-induced swirl and lateral cross-flow directly upstream of the test object. The remaining outer perimeter ($75\%$ of the outlet area) will be covered with $2\text{ mm}$ mesh ($\beta = 69.4\%$) to equalize back-pressure and prevent bypass leakage around the honeycomb block.

> *Refer to `CAD_Designs/` for the layout drawing of the outlet flow-straightener assembly.*  
> *[Close-up photographs of the inlet wire mesh and the completed $22\text{ cm} \times 22\text{ cm}$ straw honeycomb core surrounded by outer mesh are provided in `Images/`.]*

---

### 4.3 Test Section

* **Dimensions:** $44\text{ cm} \times 44\text{ cm}$ cross-section, $50\text{ cm}$ length.
* **Viewing & Access Window:** A $20\text{ cm} \times 20\text{ cm}$ openable transparent window will be centered on the side wall, aligned directly with the $22\text{ cm} \times 22\text{ cm}$ honeycomb core. Because the blower configuration maintains positive gauge pressure inside the test section, any slight window-seal imperfections will vent outward rather than pulling disturbed room air inward, while flush internal seams will preserve the wall boundary layer ($Re_{x,\text{ts}} \approx 3.49 \times 10^5$).

> *Refer to `CAD_Designs/` for the CAD model of the $50\text{ cm}$ test section and hinged viewing window.*  
> *[Photographs of the built test section and openable $20\text{ cm} \times 20\text{ cm}$ window are provided in `Images/`.]*

---

### 4.4 Diffuser

* **Dimensions:** $40\text{ cm}$ length, expanding smoothly from $44\text{ cm} \times 44\text{ cm}$ to $51\text{ cm} \times 51\text{ cm}$ at a $5^\circ$ half-angle ($AR_d = 1.34$) before exhausting openly to ambient room air.
* **Purpose:** Provides up to $44.6\%$ ideal static pressure recovery without inducing boundary-layer stall, reducing upstream fan loading within the $1.60\text{ m}$ length budget.

> *Refer to `CAD_Designs/` for the $5^\circ$ diffuser panel geometry.*  
> *[Photographs of the assembled diffuser attached to the test-section exit are provided in `Images/`.]*

---

## 5. References

* Bell, J. H., & Mehta, R. D. (1988). *Contraction Design for Small Low-Speed Wind Tunnels*. NASA Contractor Report 177488 (NASA-CR-177488).
* Mehta, R. D., & Bradshaw, P. (1979). Design rules for small low speed wind tunnels. *The Aeronautical Journal*, 83(827), 443–453.
* KODEN Co., Ltd. *CFF432TPA Industrial Tripod Fan (43.5 cm) Product Specifications*.
