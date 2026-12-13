# The Science: Substellar Kinematics & Near-Infrared Diagnostics

[← Back to Project Overview](../README.md) · [Results](results.md) · [Process & Pipeline](process.md) · [Acronyms](acronyms.md)

---

## 1. Two-Epoch Tangent-Plane Proper Motion

Given an archival celestial position $(\alpha_1, \delta_1)$ at Julian year $t_1$ with astrometric uncertainties $(\sigma_{\alpha*,1}, \sigma_{\delta,1})$ and a *Roman* WFI `L4` position $(\alpha_2, \delta_2)$ at epoch $t_2 > t_1$ (both registered to the *Gaia* ICRS frame), the tangent-plane proper-motion components are

$$\mu_{\alpha*} = \frac{(\alpha_2 - \alpha_1)\cos\bar{\delta}}{t_2 - t_1}, \qquad \mu_\delta = \frac{\delta_2 - \delta_1}{t_2 - t_1},$$

with total proper motion $\mu = \sqrt{\mu_{\alpha*}^2 + \mu_\delta^2}$ and propagated uncertainty

$$\sigma_{\mu_{\alpha*}} = \frac{\sqrt{\sigma_{\alpha*,1}^2 + \sigma_{\alpha*,2}^2}}{t_2 - t_1}, \qquad \sigma_{\mu_\delta} = \frac{\sqrt{\sigma_{\delta,1}^2 + \sigma_{\delta,2}^2}}{t_2 - t_1}.$$

Across a $\Delta t = 12\text{ yr}$ baseline (e.g., 2014 VISTA / HST / DECam $\to$ 2026–2027 *Roman* WFI) with $\sim 12\text{ mas}$ combined centroid uncertainty, the $5\sigma$ proper-motion floor reaches $\mu \approx 5\text{ mas yr}^{-1}$—sensitive to thin-disk free-floating planets out to $\sim 200\text{ pc}$ and thick-disk/halo brown dwarfs ($v_{\tan} \sim 80\text{–}250\text{ km s}^{-1}$) beyond $1\text{ kpc}$.

## 2. Reduced Proper Motion ($H_J$) vs. High-Redshift Dropouts

When trigonometric parallax is not yet measured for an isolated `AB ~ 25` candidate, **reduced proper motion** serves as a kinematic proxy for absolute magnitude:

$$H_J = J + 5\log_{10}\!\left(\frac{\mu}{1\text{ arcsec yr}^{-1}}\right) + 5 = M_J + 5\log_{10}\!\left(\frac{v_{\tan}}{4.74047\text{ km s}^{-1}}\right).$$

Stationary high-redshift Lyman-break galaxies and quasars have $\mu / \sigma_\mu < 3$, whereas genuine T/Y dwarfs and metal-poor halo L/T subdwarfs occupy distinct loci in $(H_J,\, \mathrm{F106}-\mathrm{F129},\, \mathrm{F129}-\mathrm{F158})$ color–kinematic space due to strong $\mathrm{H}_2\mathrm{O}$, $\mathrm{CH}_4$, and collision-induced $\mathrm{H}_2$ absorption above $1.3\,\mu\mathrm{m}$.

## 3. Common-Proper-Motion (CPM) Benchmark Companions

For ultracool candidates located within projected angular separation $\rho$ of a *Gaia* DR4 star with parallax $\varpi_A$ and proper motion $(\mu_{\alpha*,A}, \mu_{\delta,A})$, co-moving physical companionship is tested via the normalized proper-motion difference

$$\chi^2_{\mathrm{CPM}} = \frac{(\mu_{\alpha*} - \mu_{\alpha*,A})^2}{\sigma_{\mu_{\alpha*}}^2 + \sigma_{\mu_{\alpha*,A}}^2} + \frac{(\mu_\delta - \mu_{\delta,A})^2}{\sigma_{\mu_\delta}^2 + \sigma_{\mu_{\delta,A}}^2}$$

and projected physical separation $s_{\mathrm{AU}} = \rho_{\mathrm{arcsec}} / (\varpi_{A,\mathrm{mas}} / 1000)$. Benchmark companions inherit the *Gaia* host's exact distance, metallicity, and age calibration.
