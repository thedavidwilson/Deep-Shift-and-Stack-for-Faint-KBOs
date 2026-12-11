# Acronyms & Glossary

[← Back to Project Overview](../README.md) · [Results](results.md) · [Process & Pipeline](process.md) · [The Science](science.md)

---

This page lists the astronomy, survey, instrumentation, and software acronyms used across this repository and its documentation, sorted alphabetically.

| Acronym | Spelled Out | Brief Description |
| :--- | :--- | :--- |
| **A&A** | Astronomy & Astrophysics | Peer-reviewed European journal for astronomy and astrophysics research. |
| **AB** | Oke & Gunn AB Magnitude System | Flux-density magnitude scale referenced to 3631 Jy ($m_{\text{AB}} = -2.5\log_{10}(f_\nu / 3631\,\text{Jy})$). |
| **ADES** | Astrometry Data Exchange Standard | International Astronomical Union XML/PSV format for submitting minor-body astrometry to the Minor Planet Center. |
| **ADQL** | Astronomical Data Query Language | SQL-like query language used by Virtual Observatory TAP archives such as the NOIRLab Astro Data Archive. |
| **AI** | Artificial Intelligence | Machine-learning models used here for multimodal cutout embedding and real/bogus candidate vetting. |
| **AJ** | The Astronomical Journal | Peer-reviewed scientific journal published by the American Astronomical Society covering observational and Solar System astronomy. |
| **ApJ** | The Astrophysical Journal | Peer-reviewed journal published by the American Astronomical Society. |
| **AU** | Astronomical Unit | Mean Earth–Sun distance ($1.495978707 \times 10^8\,\text{km}$), used for Solar System heliocentric distances. |
| **CCD** | Charge-Coupled Device | Solid-state imaging detector array; DECam mosaics consist of 62 science CCDs. |
| **COSMOS** | Cosmic Evolution Survey | Extragalactic deep-field survey centered near $\text{RA} \approx 150.1^\circ, \text{Dec} \approx +2.2^\circ$ with deep multi-epoch optical/IR coverage. |
| **COSMOS-Web** | COSMOS-Web JWST Treasury Survey | Wide-area JWST NIRCam and MIRI imaging survey (PID 1727) covering $0.54\,\text{deg}^2$ in the COSMOS field. |
| **CPU** | Central Processing Unit | General-purpose host processor used for local pipeline execution and NumPy/SciPy fallback kernels. |
| **CSV** | Comma-Separated Values | Plain-text tabular file format used to store candidate summaries and benchmark outputs. |
| **CTIO** | Cerro Tololo Inter-American Observatory | NSF NOIRLab observatory in Chile housing the Victor M. Blanco 4 m telescope. |
| **Dec** | Declination | Celestial latitude coordinate in the equatorial (ICRS) system, measured north or south of the celestial equator. |
| **DECam** | Dark Energy Camera | 570-megapixel wide-field optical imager ($0.263''\,\text{pix}^{-1}$) mounted on the Blanco 4 m telescope at CTIO. |
| **DEEP** | DECam Ecliptic Exploration Project | Deep multi-epoch Blanco/DECam shift-and-stack survey targeting faint trans-Neptunian objects near the ecliptic. |
| **FITS** | Flexible Image Transport System | Standard astronomical data format for calibrated exposures, variance maps, and WCS headers. |
| **FWHM** | Full Width at Half Maximum | Width of a point-spread function at half its peak intensity, measuring image sharpness. |
| **GB** | Gigabyte | Unit of digital storage ($10^9$ bytes) used when quoting exposure-stack sizes. |
| **GPU** | Graphics Processing Unit | Parallel accelerator used by JAX and KBMOD for high-throughput shift-and-stack velocity grid searches. |
| **HDU** | Header Data Unit | Individual header-and-array extension inside a multi-extension FITS file (e.g., one DECam CCD per HDU). |
| **IAU** | International Astronomical Union | International body overseeing astronomical standards and minor-planet designations. |
| **ICRS** | International Celestial Reference System | Standard celestial coordinate frame for right ascension and declination. |
| **JADES** | JWST Advanced Deep Extragalactic Survey | Deep multi-band JWST NIRCam and NIRSpec survey (PID 1180/1210/3215) in the GOODS-S and GOODS-N fields. |
| **JAX** | Just After Execution (Google JAX) | Python library for vectorized, JIT-compiled numerical computing on CPU and GPU. |
| **JPL** | Jet Propulsion Laboratory | NASA center operating the Horizons Solar System ephemeris and Small-Body Database services. |
| **JWST** | James Webb Space Telescope | 6.5 m space-based infrared observatory orbiting the Sun–Earth L2 point. |
| **KBMOD** | Kernel-Based Moving Object Detection | GPU-accelerated matched-filter shift-and-stack software package for discovering faint moving Solar System objects. |
| **KBO** | Kuiper Belt Object | Icy minor body orbiting the Sun beyond Neptune ($d \gtrsim 30\,\text{AU}$). |
| **KBO0003** | Kuiper Belt Object Candidate 0003 | Internal tracklet identifier for our verified DECam `HDU 7 / S28` KBO candidate (`VR = 25.86`, Gate A `PASS`). |
| **L2** | Second Sun–Earth Lagrange Point | Gravitational equilibrium point $\sim 1.5\times 10^6\,\text{km}$ beyond Earth from the Sun, where JWST orbits. |
| **MAST** | Mikulski Archive for Space Telescopes | NASA astronomical data archive hosting public JWST, Hubble, and TESS observations. |
| **MBA** | Main Belt Asteroid | Minor planet orbiting between Mars and Jupiter ($d \approx 2.0\text{–}3.5\,\text{AU}$). |
| **MIRI** | Mid-Infrared Instrument | Mid-infrared (5–28 $\mu\text{m}$) camera and spectrograph aboard JWST. |
| **MJD** | Modified Julian Date | Continuous day count ($\text{JD} - 2400000.5$) used for exposure timestamps. |
| **MPC** | Minor Planet Center | IAU clearinghouse for Solar System minor-body astrometry, orbits, and designations. |
| **NASA** | National Aeronautics and Space Administration | U.S. space agency operating JWST, TESS, and JPL archival services. |
| **NIRCam** | Near-Infrared Camera | Primary 0.6–5 $\mu\text{m}$ imaging instrument aboard JWST. |
| **NIRSpec** | Near-Infrared Spectrograph | Multi-object near-infrared spectrograph aboard JWST. |
| **NOIRLab** | NSF NOIRLab | US national center for ground-based optical-infrared astronomy, operating the Astro Data Archive for DECam. |
| **NSF** | U.S. National Science Foundation | U.S. federal agency funding NOIRLab and the Blanco 4 m / DECam facility. |
| **OBS** | Observatory Code / Observation Identifier | Shorthand in ADES/MPC astrometry records identifying the observing station (e.g., `W84` for Blanco/DECam). |
| **PID** | Program Identifier | Numeric observing-program ID used to query JWST visits in MAST. |
| **PNG** | Portable Network Graphics | Lossless raster image format used to render candidate cutout stamps for multimodal vetting. |
| **PSF** | Point-Spread Function | Two-dimensional spatial response of a telescope and detector to a point source. |
| **PSV** | Pipe-Separated Values | Plain-text delimited format (`|`) used for MPC ADES astrometric submissions. |
| **RA** | Right Ascension | Celestial longitude coordinate in the equatorial (ICRS) system. |
| **RMS** | Root Mean Square | Quadratic mean dispersion metric used to quantify sky-background noise and astrometric residuals. |
| **S/N** | Signal-to-Noise Ratio | Ratio of a source's measured signal to its background/photometric uncertainty (denoted $\nu$ in matched-filter form). |
| **SARC** | Singletons and Archival Observations Committee | MPC committee overseeing review and approval of archival observatory submissions (including DECam `W84`). |
| **SBDB** | Small-Body Database | JPL Solar System database and `sb_ident` API used to clear candidates against known asteroids and KBOs. |
| **SkyBoT** | Sky Body Tracker | IMCCE Virtual Observatory service for identifying known Solar System objects in a field of view at a given epoch. |
| **TAP** | Table Access Protocol | Virtual Observatory web protocol for executing ADQL queries against astronomical catalogs. |
| **TBD** | To Be Determined | Placeholder indicating a real-sky count or measurement not yet executed. |
| **TESS** | Transiting Exoplanet Survey Satellite | NASA space telescope archived in MAST alongside JWST and Hubble data. |
| **UNCOVER** | Ultradeep NIRSpec and NIRCam ObserVations before the Epoch of Reionization | Public JWST Treasury survey (PID 2561) targeting the Abell 2744 lensing cluster field. |
| **VR** | Visual-Red Broadband Filter | Wide optical passband (~500–760 nm) on DECam maximizing sensitivity for faint reflected-sunlight KBO searches. |
| **WCS** | World Coordinate System | FITS header mapping between detector pixel coordinates and celestial sky coordinates. |
