# The Science

[← Back to Project Overview](../README.md) · [Results](results.md) · [Process & Pipeline](process.md) · [Acronyms](acronyms.md)

---

## 1. Apparent Opposition Motion of KBOs and MBAs

Near opposition, Earth's orbital speed $v_\oplus = \sqrt{GM_\odot / (1\,\text{AU})} \approx 29.78\,\text{km s}^{-1}$ drives an apparent retrograde motion across the sky for outer Solar System bodies. For a body on a circular orbit at heliocentric distance $d$ (in AU), the apparent retrograde angular rate at opposition is:

$$\dot{\theta}_{\text{opp}}(d) = \frac{v_\oplus}{1\,\text{AU}} \left(\frac{1 - d^{-1/2}}{d - 1}\right) \approx 147.84''\,\text{hr}^{-1} \left(\frac{1 - d^{-1/2}}{d - 1}\right)$$

This scaling cleanly separates dynamical populations by sky-plane speed:

* **Classical KBOs ($d \approx 40\text{–}45\,\text{AU}$):** $\dot{\theta}_{\text{opp}} \approx 2.86\text{–}3.19''\,\text{hr}^{-1}$ ($\sim 11\text{–}12\,\text{DECam pixels hr}^{-1}$ at $0.263''\,\text{pix}^{-1}$).
* **Inner / Plutino KBOs ($d \approx 30\,\text{AU}$):** $\dot{\theta}_{\text{opp}} \approx 4.16''\,\text{hr}^{-1}$.
* **Scattered and detached KBOs ($d \approx 70\text{–}100\,\text{AU}$):** $\dot{\theta}_{\text{opp}} \approx 1.34\text{–}1.89''\,\text{hr}^{-1}$.
* **Main Belt Asteroids ($d \approx 2.2\text{–}3.2\,\text{AU}$):** $\dot{\theta}_{\text{opp}} \approx 29\text{–}40''\,\text{hr}^{-1}$.

Over a 2–4 hour sequence, a classical KBO moves $6\text{–}13''$, crossing multiple PSF widths so it cannot be recovered by a static coadd, yet stays nearly linear in sky-plane velocity so a constant-$(v_x, v_y)$ shift-and-stack search remains coherent.

## 2. Matched-Filter Shift-and-Stack Statistics

Individual exposures of $r \sim 24\text{–}26$ KBOs (diameters $\sim 30\text{–}100\,\text{km}$ for typical 4–10% geometric albedos) yield single-frame point-source S/N of $\sim 1.5\text{–}2.5$. Given $N$ background-subtracted images $I_i$, variance maps $V_i$ (inverse variance $W_i = V_i^{-1}$, with $W_i = 0$ on masked pixels), and normalized PSF kernels $P_i$, the optimal linear matched-filter statistics are:

$$\Psi_i = (I_i W_i) \star P_i, \qquad \Phi_i = W_i \star P_i^2$$

Shifting each exposure by $(-v_x \Delta t_i, -v_y \Delta t_i)$ and summing yields the stacked likelihood (S/N) and maximum-likelihood flux:

$$\nu(x, y) = \frac{\sum_i \Psi_i(x + v_x \Delta t_i, y + v_y \Delta t_i)}{\sqrt{\sum_i \Phi_i(x + v_x \Delta t_i, y + v_y \Delta t_i)}}, \qquad \hat{F} = \frac{\Psi_{\text{stack}}}{\Phi_{\text{stack}}}, \qquad \sigma_F = \Phi_{\text{stack}}^{-1/2}$$

For uniform depth across $N$ exposures, $\nu$ scales as $\sqrt{N}$: a source at single-frame $\text{S/N} = 2.0$ reaches $\nu \approx 7.7$ in $N = 15$ frames and $\nu \approx 12.6$ in $N = 40$ frames.

## 3. Selection Biases & False-Positive Modes

* **Look-elsewhere effect:** Testing $10^3\text{–}10^4$ trial velocity vectors across millions of pixels creates a large trials factor, requiring a threshold of $\nu \ge 7$ (rather than $5\sigma$) and empirical calibration against a prograde null-velocity control cone.
* **Single-frame cosmic rays and satellite streaks:** One unmasked cosmic ray or streak pixel can push $\nu$ above 7 in a mean stack. Leave-one-out $\nu_{\text{clip}}$ filtering, median/sigma-clipped cutouts, and multimodal vetting (`gemini-embedding-2` + `gemini-decision-1`) suppress these single-epoch contaminants.
* **Bad columns and static residuals:** Imperfect subtraction of bright stars or detector column defects can align into false tracks at slow trial velocities. Comparing mean, median, and clipped stamps alongside the epoch flux strip exposes fixed-pattern residuals.
* **Velocity-step smearing:** If the velocity grid spacing $\Delta v$ exceeds $\sim \text{FWHM} / T_{\text{span}}$, a real KBO drifts by more than one PSF width over the sequence duration $T_{\text{span}}$, lowering recovered S/N and biasing the completeness function at the faint end.
