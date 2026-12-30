# Acronyms & Glossary

[← Back to Project Overview](../README.md) · [Results](results.md) · [Process & Pipeline](process.md) · [The Science](science.md)

---

This page lists the astronomy, survey, instrumentation, and software acronyms used across this repository and its documentation, sorted alphabetically.

| Acronym | Spelled Out | Brief Description |
| :--- | :--- | :--- |
| **AB** | AB Magnitude System | Monochromatic flux-density magnitude scale defined such that $m_{\mathrm{AB}} = -2.5\log_{10}(f_\nu / 3631\text{ Jy})$. |
| **ASDF** | Advanced Scientific Data Format | Hierarchical metadata and array file format (`_wcs.asdf`, `_cal.asdf`) used by Roman Space Telescope data products. |
| **AU** | Astronomical Unit | Mean Earth–Sun distance ($1.495978707 \times 10^8\text{ km}$), used for wide-companion projected physical separations. |
| **AWS** | Amazon Web Services | Cloud platform hosting the public `s3://stpubdata` MAST archive bucket with sponsored Open Data egress. |
| **CIA** | Collision-Induced Absorption | Broad near-infrared opacity from $\mathrm{H}_2\text{–}\mathrm{H}_2$ and $\mathrm{H}_2\text{–}\mathrm{He}$ collisions that suppresses $H$- and $K$-band flux in metal-poor halo subdwarfs. |
| **CPM** | Common Proper Motion | Shared sky motion between a faint substellar candidate and a nearby *Gaia* host star indicating gravitational binding. |
| **DECam** | Dark Energy Camera | 570-megapixel wide-field optical/far-red imager on the 4 m Blanco telescope at Cerro Tololo. |
| **DELVE** | DECam Local Volume Exploration Survey | Wide-area NOIRLab DECam imaging survey providing multi-band optical/far-red archival baselines. |
| **DSS2** | Digitized Sky Survey (Second Generation) | STScI digitized scans of POSS-II and UKST photographic sky-survey plates from the 1980s–1990s. |
| **ESA** | European Space Agency | Intergovernmental space organization operating the Gaia mission. |
| **ESO** | European Southern Observatory | Intergovernmental astronomy organization operating the VISTA survey telescope at Paranal. |
| **FFP** | Free-Floating Planet | Isolated planetary-mass object ($M \lesssim 13\,M_{\mathrm{Jup}}$) not gravitationally bound to a host star. |
| **GPT** | Generative Pre-trained Transformer | Large language model family optionally used as an independent cross-provider referee. |
| **HLWAS** | High-Latitude Wide-Area Survey | Roman Space Telescope Core Community Survey imaging $\sim 2{,}000\text{ deg}^2$ in deep near-infrared bands. |
| **HSCv3** | Hubble Source Catalog (Version 3) | Astrometrically calibrated MAST source catalog across archival Hubble Space Telescope exposures. |
| **HST** | Hubble Space Telescope | 2.4 m space observatory providing 10–25 year archival optical and `WFC3-IR` baselines. |
| **ICRS** | International Celestial Reference System | Standard quasi-inertial celestial coordinate system anchored by extragalactic radio/optical sources. |
| **IR** | Infrared | Electromagnetic radiation longer than visible wavelengths where cool brown dwarfs and rogue planets emit most of their flux. |
| **LMC** | Large Magellanic Cloud | Nearby dwarf satellite galaxy of the Milky Way targeted by VISTA VMC and Roman commissioning programs (`1006`, `1047`). |
| **MAD** | Median Absolute Deviation | Robust scale estimator ($\sigma \approx 1.4826 \times \mathrm{MAD}$) used to measure residual astrometric scatter without outlier bias. |
| **MAST** | Mikulski Archive for Space Telescopes | NASA archive operated by STScI hosting Roman, HST, JWST, and TESS public datasets. |
| **NIR** | Near-Infrared | Wavelength regime (~0.8–2.5 µm) covered by Roman WFI, VISTA, UKIDSS, and HST WFC3-IR. |
| **NOIRLab** | NSF NOIRLab | U.S. national center for ground-based optical-infrared astronomy operating the DECam Astro Data Archive. |
| **NSC** | NOIRLab Source Catalog | All-sky astrometric and photometric catalog re-reduced from public DECam and Mosaic exposures. |
| **PM** | Proper Motion | Apparent angular motion of a celestial object across the sky, typically expressed in milliarcseconds per year (`mas/yr`). |
| **POSS** | Palomar Observatory Sky Survey | Northern photographic sky surveys (POSS-I and POSS-II) conducted with the 48-inch Oschin Schmidt telescope at Palomar. |
| **PS1** | Panoramic Survey Telescope and Rapid Response System (Pan-STARRS1) | Wide-field optical/far-red (`g`, `r`, `i`, `z`, `y`) survey covering $\delta > -30^\circ$, providing 12–16 year first-epoch positions via MAST DR2. |
| **RA** | Right Ascension | Celestial longitude coordinate measured eastward along the celestial equator in degrees or hours. |
| **RPM** | Reduced Proper Motion | Kinematic absolute-magnitude proxy $H_m = m + 5\log_{10}(\mu_{\mathrm{arcsec/yr}}) + 5$ separating disk dwarfs, halo subdwarfs, and stationary galaxies. |
| **S3** | Simple Storage Service | AWS object-storage protocol used for direct HTTPS/cloud access to Roman public products. |
| **SIMBAD** | Set of Identifications, Measurements and Bibliography for Astronomical Data | CDS astronomical object database checked to clear known brown dwarfs and high-proper-motion stars. |
| **SNR** | Signal-to-Noise Ratio | Ratio of measured signal (e.g., total proper motion $\mu$) to its propagated uncertainty ($\sigma_\mu$). |
| **STScI** | Space Telescope Science Institute | Science operations center for HST, JWST, and the Nancy Grace Roman Space Telescope. |
| **TAP** | Table Access Protocol | Virtual Observatory web protocol for executing remote ADQL queries against catalog servers. |
| **UKIDSS** | UKIRT Infrared Deep Sky Survey | Deep Northern/equatorial near-infrared sky survey (`Y`, `J`, `H`, `K`) providing 15+ year first-epoch positions. |
| **UKST** | United Kingdom Schmidt Telescope | 1.2 m wide-field survey telescope at Siding Spring Observatory that acquired Southern photographic plates (`B`, `R`, `I`) for DSS2 and SuperCOSMOS. |
| **UT** | Universal Time | Civil/astronomical time standard referenced to the prime meridian; historical POSS headers are checked for $\pm 1\text{ day}$ UT-rollover errors. |
| **VHS** | VISTA Hemisphere Survey | Wide-area Southern near-infrared (`J`, `K_s`) ESO survey providing 2010–2020 archival baselines. |
| **VIDEO** | VISTA Deep Extragalactic Observations Survey | Deep multi-band ESO VISTA near-infrared survey overlapping high-latitude deep fields. |
| **VISTA** | Visible and Infrared Survey Telescope for Astronomy | 4.1 m wide-field near-infrared survey telescope operated by ESO at Paranal Observatory. |
| **VMC** | VISTA Magellanic Clouds Survey | Deep multi-epoch near-infrared ESO survey of the Large and Small Magellanic Clouds (overlapping Roman commissioning `1006`). |
| **WCS** | World Coordinate System | Geometric calibration mapping sky coordinates (RA, Dec) to detector pixel coordinates. |
| **WFC3** | Wide Field Camera 3 | Optical/UV and near-infrared (`WFC3-IR`) imaging and grism instrument aboard HST. |
| **WFI** | Wide Field Instrument | Primary 300-megapixel, 18-detector near-infrared (`0.5–2.3 µm`, `0.11''/pix`, `0.28 deg²`) camera aboard Roman. |
| **WISE** | Wide-field Infrared Survey Explorer | NASA all-sky mid-infrared space mission (3.4–22 µm). |
