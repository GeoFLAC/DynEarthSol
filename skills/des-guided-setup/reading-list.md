# Reading list for DES guided setup

The background for each stage of [`SKILL.md`](SKILL.md). It is a starting point, not a closed list:
propose additions in a pull request to this file, under the stage where the reference is needed,
with one line on why it is there. Give a DOI checked on [Crossref](https://search.crossref.org)
or say that there is none.

Only citations and summaries in our own words belong here: no text from a book or paper.

## Documentation, for every stage

- DynEarthSol user documentation: <https://geoflac.github.io/DynEarthSol/>. Parameter names and
  meanings are also in `examples/defaults.cfg` and `./dynearthsol2d --help`.
- The fundamentals tutorials of that documentation, by stage, written for the same reader:
  [Your first model](https://geoflac.github.io/DynEarthSol/docs/tutorial/first-model) (stage 1),
  [Gravity and initial stress](https://geoflac.github.io/DynEarthSol/docs/tutorial/gravity)
  (stage 3), [Quasi-static with the explicit solver](https://geoflac.github.io/DynEarthSol/docs/tutorial/explicit-solver)
  (stage 5) and [Looking at results in ParaView](https://geoflac.github.io/DynEarthSol/docs/tutorial/paraview)
  (stage 6, with the same core-complex frames).
- Turcotte, D. L. and Schubert, G. (2014). *Geodynamics*, 3rd ed. Cambridge: Cambridge University
  Press. doi:10.1017/cbo9780511843877. The common ground for the physics. It is cited below by chapter
  title; the references taken from its reference list are under **From Turcotte and Schubert**.

## The method (all stages)

DES solves the momentum equation explicitly, with dynamic relaxation and scaled inertia, on an
unstructured mesh that is rebuilt when it distorts. Read these before stage 5.

- Shyu, C. J. and others (2026). DynEarthSol v2.0: An Efficient Explicit Lagrangian Solver for Geodynamics, Surface Processes, and Earthquake-Cycle Dynamics. Preprint, *EGUsphere*. doi:10.5194/egusphere-2026-2922
- Choi, E., Tan, E., Lavier, L. L., and Calo, V. M. (2013). DynEarthSol2D: An efficient unstructured finite element method to study long-term tectonic deformation. *Journal of Geophysical Research: Solid Earth*, 118, 2429-2444. doi:10.1002/jgrb.50148
- Cundall, P. A. and Board, M. (1988). A microcomputer program for modeling large strain plasticity problems. In *Numerical Methods in Geomechanics*, ed. G. Swoboda, Rotterdam: Balkema, pp. 2101-2108. (no DOI)
- Poliakov, A. N. B., Cundall, P. A., Podladchikov, Y. Y., and Lyakhovsky, V. A. (1993). An Explicit Inertial Method for the Simulation of Viscoelastic Flow: An Evaluation of Elastic Effects on Diapiric Flow in Two- and Three- Layers Models. *Flow and Creep in the Solar System: Observations, Modeling and Theory*, 175-195. doi:10.1007/978-94-015-8206-3_12
- Goldberg, D. (1991). What every computer scientist should know about floating-point arithmetic. *ACM Computing Surveys*, 23, 5-48. doi:10.1145/103162.103163

- Shyu et al. (2026) describes DES v2.0: the 3D solver, the coupling with goSPL and rate-and-state
  friction. The GMD paper replaces it once published.
- Choi et al. (2013) is the method paper of the 2D code: the explicit solver, mass scaling and
  remeshing.
- Cundall and Board (1988) and Poliakov et al. (1993) are the explicit, inertial approach that DES
  follows: why a dynamic solver with scaled inertia reaches the quasi-static solution.
- Goldberg (1991) is for the bit-for-bit comparisons of serial and parallel runs.

## Stage 1. Geometry and mesh

Turcotte and Schubert: *Plate Tectonics*.

**From Turcotte and Schubert**

**Core**
- Tapponnier, P. and Molnar, P. (1977). Active faulting and tectonics in China. J. Geophys. Res., 82, 2905–30. doi:10.1029/jb082i020p02905

**Further**
- Brewer, J. A., Smithson, S. B., Oliver, J. E., Kaufman, S., and Brown, L. D. (1980). The Laramide orogeny: Evidence from COCORP deep crustal seismic profiles in the Wind River Mountains, Wyoming. Tectonophysics, 62, 165–89. doi:10.1016/0040-1951(80)90191-2
- Cook, F. A., Albaugh, D. S., Brown, L. D., Kaufman, S., Oliver, J. E. and Hatcher, R. D. (1979). Thin-skinned tectonics in the crystalline southern Appalachians: COCORP seismic reflection profiling of the Blue Ridge and Inner Piedmont. Geology, 7, 563–67. doi:10.1130/0091-7613(1979)7<563:ttitcs>2.0.co;2
- Currie, J. B., Patnode, H. W., and Trump, R. P. (1962). Development of folds in sedimentary strata. Geol. Soc. Am. Bull., 73, 655–74. doi:10.1130/0016-7606(1962)73[655:dofiss]2.0.co;2
- Isacks, B. L. and Barazangi, M. (1977). Geometry of Benioff zones: Lateral segmentation and downwards bending of the subducted lithosphere. In Island Arcs, Deep Sea Trenches, and Back-Arc Basins, Washington, DC: American Geophysical Union, pp. 99–114. [Maurice Ewing Series 1; the e-book edition prints the wrong editors] doi:10.1029/me001p0099
- Isacks, B. L., Oliver, J., and Sykes, L. R. (1968). Seismology and the new global tectonics. J. Geophys. Res., 73, 5855–99. doi:10.1029/jb073i018p05855
- Morgan, W. J. (1968). Rises, trenches, great faults, and crustal blocks. J. Geophys. Res., 73, 1959–82. doi:10.1029/jb073i006p01959
- Sandwell, D. T. and Schubert, G. (1992). Evidence for retrograde lithospheric subduction on Venus. Science, 257, 766–70. doi:10.1126/science.257.5071.766
- Schmid, S. M., Pfiffner, O. A., Schönborn, G., Froitzheim, N., and Kissling, E. (1997). Integrated cross section and tectonic evolution of the Alps along the eastern traverse. In Deep Structure of the Swiss Alps: Results of NRP 20, eds. O. A. Pfiffner, P. Lehrer, P. Heitzmann, S. Mueller, and A. Steck, Cambridge, MA: Birkhäuser, pp. 289–304. [Crossref dates the volume 1995; editors and place as printed] doi:10.1007/978-3-0348-9098-4_22
- Wilson, J. T. (1966). Did the Atlantic close and then reopen? Nature, 211, 676–81. doi:10.1038/211676a0
- Zhao, W., Nelson, K. D., and Team, P. I. (1993). Deep seismic reflection evidence for continental underthrusting beneath southern Tibet. Nature, 366, 557–59. [the e-book edition prints the third author as "Team, P. I.", apparently the Project INDEPTH team — check] doi:10.1038/366557a0

## Stage 2. Materials and rheology

Turcotte and Schubert: *Stress and Strain in Solids*; *Elasticity and Flexure*; *Rock Rheology*;
*Fluid Mechanics*.

**From Turcotte and Schubert**

**Core**
- Ashby, M. F. and R. A. Verrall (1978). Micromechanisms of flow and fracture and their relevance to the rheology of the upper mantle. Phil. Trans. Roy. Soc. London, 288A, 59–95. doi:10.1098/rsta.1978.0006
- Calmant, S., Francheteau, J. and Cazenave, A. (1990). Elastic layer thickening with age of the oceanic lithosphere: A tool for prediction of the age of volcanoes or oceanic crust. Geophys. J. Int., 100, 59–67. doi:10.1111/j.1365-246x.1990.tb04567.x
- Gordon, R. B. (1965). Diffusion creep in the Earth's mantle. J. Geophys. Res., 70, 2413–18. doi:10.1029/jz070i010p02413
- Griggs, D. T., Turner, F. J. and Heard, H. C. (1960). Deformation of rocks at 500°C to 800°C. Geol. Soc. Am. Memoir, 79, 39–104. doi:10.1130/mem79-p39
- Karato, S. and Wu, P. (1993). Rheology of the upper mantle: A synthesis. Science, 260, 771–78. doi:10.1126/science.260.5109.771
- Watts, A. B. (1976). Gravity and bathymetry in the central Pacific ocean. J. Geophys. Res., 81, 1533–53. doi:10.1029/jb081i008p01533

**Further**
- Bau, H. H. (1980). Experimental and theoretical studies of natural convection in laboratory-scale models of geothermal systems. Ph.D. thesis, Cornell University, Ithaca, NY. (no DOI)
- Dorman, L. M. and Lewis, B. T. R. (1972). Experimental isostasy: 3. Inversion of the isostatic Green function and lateral density changes. J. Geophys. Res., 77, 3068–77. doi:10.1029/jb077i017p03068
- Haxby, W. F. and Turcotte, D. L. (1978). On isostatic geoid anomalies. J. Geophys. Res., 83, 5473–78. doi:10.1029/jb083ib11p05473
- Olson, P. and Singer, H. (1985). Creeping plumes. J. Fluid Mech., 158, 511–31. doi:10.1017/s0022112085002749

## Stage 3. Initial conditions (temperature, stress, weak zones)

Turcotte and Schubert: *Heat Transfer*; *Gravity*.

**From Turcotte and Schubert**

**Core**
- Carslaw, H. S. and Jaeger, J. C. (1959). Conduction of Heat in Solids. 2nd edn., London: Oxford University Press, 510 pp. (no DOI)
- McKenzie, D. (1978). Some remarks on the development of sedimentary basins. Earth Planet. Sci. Lett., 40, 25–32. doi:10.1016/0012-821x(78)90071-7
- Sclater, J. G., Jaupart, C., and Galson, D. (1980). The heat flow through oceanic and continental crust and the heat loss of the Earth. Rev. Geophys. Space Phys., 18, 269–311. doi:10.1029/rg018i001p00269
- White, R. and McKenzie, D. (1989). Magmatism at rift zones: The generation of volcanic continental margins and flood basalts. J. Geophys. Res., 94, 7685–729. doi:10.1029/jb094ib06p07685

**Further**
- Crough, S. T. (1978). Thermal origin of mid-plate hot-spot swells. Geophys. J. Roy. Astron. Soc., 55, 451–69. doi:10.1111/j.1365-246x.1978.tb04282.x
- Gough, D. I. and Bell, J. S. (1982). Stress orientations from borehole wall fractures with examples from Colorado, east Texas, and northern Canada. Canad. J. Earth Sci., 19, 1358–70. doi:10.1139/e82-118
- Johnson, H. P. and Carlson, R. L. (1992). Variation of sea floor depth with age: A test of models based on drilling results. Geophys. Res. Lett., 19, 1971–74. doi:10.1029/92gl01946
- Lister, C. R. B., Sclater, J. G., Davis, E. E., Villinger, H., and Nagihara, S. (1990). Heat flow maintained in ocean basins of great age: Investigations in the north-equatorial West Pacific. Geophys. J. Int., 102, 603–30. doi:10.1111/j.1365-246x.1990.tb04586.x
- Stefan, J. (1891). Über die Theorie der Eisbildung, insbesondere über die Eisbildung im Polarmeere. Ann. Physik Chem., 42, 269–86. doi:10.1002/andp.18912780206
- Wright, T. L., Peck, D. L., and Shaw, H. R. (1976). Kilauea lava lakes: Natural laboratories for study of cooling, crystallization, and differentiation of basaltic magma. In The Geophysics of the Pacific Ocean Basin and its Margin, eds. G. H. Sutton, M. H. Manghnani, R. Moberly, and E. U. McAfee, vol. 19 of Geophysical Monograph Series, Washington, D.C.: American Geophysical Union, pp. 375–90. (no DOI)

## Stage 4. Boundary conditions

**From Turcotte and Schubert**

**Core**
- Haskell, N. A. (1935). The motion of a viscous fluid under a surface load. Physics, 6, 265–69. doi:10.1063/1.1745329

**Further**
- DeMets, C., Gordon, R. G., Argus, D. F., and Stein, S. (1994). Effect of recent revisions to the geomagnetic reversal time scale on estimates of current plate motion. Geophys. Res. Lett., 21, 2191–94. doi:10.1029/94gl02118
- Savage, J. C. and Burford, R. O. (1973). Geodetic determination of relative plate motion in central California. J. Geophys. Res., 78, 832–45. doi:10.1029/jb078i005p00832
- White, D. E. (1968). Hydrology, activity and heat flow of the Steamboat Springs thermal system, Washoe County, Nevada. Professional Paper 458-C, U.S. Geological Survey. doi:10.3133/pp458c

## Faults, weak zones and localization (stages 2, 3 and 6)

Turcotte and Schubert: *Faulting*; *Flows in Porous Media*, for pore pressure.

- Buck, W. R. (1991). Modes of continental lithospheric extension. *Journal of Geophysical Research: Solid Earth*, 96, 20161-20178. doi:10.1029/91jb01485
- Lavier, L. L., Buck, W. R., and Poliakov, A. N. B. (2000). Factors controlling normal fault offset in an ideal brittle layer. *Journal of Geophysical Research: Solid Earth*, 105, 23431-23442. doi:10.1029/2000jb900108
- Cundall, P. A. (1989). Numerical experiments on localization in frictional materials. *Ingenieur-Archiv*, 59, 148-159. doi:10.1007/bf00538368
- Buck, W. R. (1988). Flexural rotation of normal faults. *Tectonics*, 7, 959-973. doi:10.1029/TC007i005p00959
- Kaus, B. J. P. (2010). Factors that control the angle of shear bands in geodynamic numerical models of brittle deformation. *Tectonophysics*, 484, 36-47. doi:10.1016/j.tecto.2009.08.042
- Choi, E. and Petersen, K. D. (2015). Making Coulomb angle-oriented shear bands in numerical tectonic models. *Tectonophysics*, 657, 94-101. doi:10.1016/j.tecto.2015.06.026
- Duretz, T., de Borst, R., and Le Pourhiet, L. (2019). Finite Thickness of Shear Bands in Frictional Viscoplasticity and Implications for Lithosphere Dynamics. *Geochemistry, Geophysics, Geosystems*, 20, 5598-5616. doi:10.1029/2019gc008531

- Buck (1991): which mode of extension (narrow rift, wide rift, core complex) a lithosphere takes,
  and what controls it.
- Lavier et al. (2000): how the thickness of the brittle layer and the rate at which a fault loses
  cohesion with strain decide between one long-lived normal fault and a series of short ones. The
  question behind `mat.cohesion0`, `mat.cohesion1`, `mat.pls0` and `mat.pls1`.
- Cundall (1989): shear bands forming in an explicit model of a frictional material, and their
  orientation, between the Coulomb and the non-dilatant angles.
- Buck (1988): why a normal fault rotates to a lower dip as it slips: flexure of the footwall.
- Kaus (2010) and Choi and Petersen (2015): what sets the dip of a shear band in a numerical
  model (friction and dilation angles, mesh resolution, the size of the weak seed in
  elements), and how to reach the Coulomb angle.
- Duretz et al. (2019): why a softening shear band takes the width of the mesh, and how a
  viscoplastic regularization gives it a finite thickness.

**From Turcotte and Schubert**

**Core**
- Bieniawski, Z. T. (1967). Mechanism of brittle fracture of rock. Part II–Experimental studies. Int. J. Rock Mech. Min. Sci., 4, 407–23. doi:10.1016/0148-9062(67)90031-9
- Byerlee, J. (1977). Friction of rocks. In Experimental Studies of Rock Friction with Application to Earthquake Prediction, ed. J. F. Evernden, Menlo Park: U.S. Geological Survey, pp. 55–77. (no DOI) The 1977 USGS proceedings has no DOI; the paper usually cited is Byerlee (1978), Friction of rocks, Pure Appl. Geophys., 116, 615–26, doi:10.1007/BF00876528.
- Cohen, S. C. (1999). Numerical models of crustal deformation in seismic zones. Adv. Geophys., 41, 133–231. doi:10.1016/s0065-2687(08)60027-8
- Hanks, T. C. (1977). Earthquake stress drops, ambient tectonic stresses and stresses that drive plate motions. Pure Appl. Geophys., 115, 441–58. doi:10.1007/bf01637120
- Savage, J. C. (1990). Equivalent strike-slip earthquake cycles in half-space and lithosphere-asthenosphere earth models. J. Geophys. Res., 95, 4873–79. doi:10.1029/jb095ib04p04873
- Thatcher, W. (1975). Strain accumulation and release mechanism of the 1906 San Francisco earthquake. J. Geophys. Res., 80, 4862–72. doi:10.1029/jb080i035p04862
- Zoback, M. D. and Healy, J. H. (1992). In situ stress measurements to 3.5 km depth in the Cajon Pass scientific research borehole: Implications for the mechanics of crustal faulting. J. Geophys. Res., 97, 5039–57. doi:10.1029/91jb02175

**Further**
- Sieh, K., Stuiver, M., and Brillinger, D. (1989). A more precise chronology of earthquakes produced by the San Andreas fault in southern California. J. Geophys. Res., 94, 603–23. [title from Crossref; the e-book edition prints the title of Shen et al. (1996)] doi:10.1029/jb094ib01p00603

## Rate-and-state friction and the earthquake cycle

- Dieterich, J. H. (1979). Modeling of rock friction: 1. Experimental results and constitutive equations. *Journal of Geophysical Research: Solid Earth*, 84, 2161-2168. doi:10.1029/jb084ib05p02161
- Ruina, A. (1983). Slip instability and state variable friction laws. *Journal of Geophysical Research: Solid Earth*, 88, 10359-10370. doi:10.1029/jb088ib12p10359
- Rice, J. R. (1993). Spatio-temporal complexity of slip on a fault. *Journal of Geophysical Research: Solid Earth*, 98, 9885-9907. doi:10.1029/93jb00191
- Ben-Zion, Y. and Rice, J. R. (1995). Slip patterns and earthquake populations along different classes of faults in elastic solids. *Journal of Geophysical Research: Solid Earth*, 100, 12959-12983. doi:10.1029/94jb03037
- Lapusta, N., Rice, J. R., Ben-Zion, Y., and Zheng, G. (2000). Elastodynamic analysis for slow tectonic loading with spontaneous rupture episodes on faults with rate- and state-dependent friction. *Journal of Geophysical Research: Solid Earth*, 105, 23765-23789. doi:10.1029/2000jb900250
- Tong, X. and Lavier, L. L. (2018). Simulation of slip transients and earthquakes in finite thickness shear zones with a plastic formulation. *Nature Communications*, 9, 3893. doi:10.1038/s41467-018-06390-z
- Lavier, L. L., Tong, X., and Biemiller, J. (2021). The Mechanics of Creep, Slow Slip Events, and Earthquakes in Mixed Brittle-Ductile Fault Zones. *Journal of Geophysical Research: Solid Earth*, 126, e2020JB020325. doi:10.1029/2020jb020325
- Herrendörfer, R., Gerya, T., and van Dinther, Y. (2018). An Invariant Rate- and State-Dependent Friction Formulation for Viscoeastoplastic Earthquake Cycle Simulations. *Journal of Geophysical Research: Solid Earth*, 123, 5018-5051. doi:10.1029/2017jb015225
- van Dinther, Y. and others (2013). The seismic cycle at subduction thrusts: 2. Dynamic implications of geodynamic simulations validated with laboratory models. *Journal of Geophysical Research: Solid Earth*, 118, 1502-1525. doi:10.1029/2012jb009479
- Sobolev, S. V. and Muldashev, I. A. (2017). Modeling Seismic Cycles of Great Megathrust Earthquakes Across the Scales With Focus at Postseismic Phase. *Geochemistry, Geophysics, Geosystems*, 18, 4387-4408. doi:10.1002/2017gc007230
- Allison, K. L. and Dunham, E. M. (2018). Earthquake cycle simulations with rate-and-state friction and power-law viscoelasticity. *Tectonophysics*, 733, 232-256. doi:10.1016/j.tecto.2017.10.021
- Thakur, P. and Huang, Y. (2021). Influence of Fault Zone Maturity on Fully Dynamic Earthquake Cycles. *Geophysical Research Letters*, 48, e2021GL094679. doi:10.1029/2021gl094679
- Erickson, B. A. and others (2020). The Community Code Verification Exercise for Simulating Sequences of Earthquakes and Aseismic Slip (SEAS). *Seismological Research Letters*, 91, 874-890. doi:10.1785/0220190248
- Lambert, V. R. and others (2025). Community-Driven Code Comparisons for Simulations of Fluid-Induced Aseismic Slip. *Journal of Geophysical Research: Solid Earth*, 130, e2024JB030601. doi:10.1029/2024jb030601

## Fault-zone structure, fluids and induced slip

- Collettini, C. and others (2011). Fault structure, frictional properties and mixed-mode fault slip behavior. *Earth and Planetary Science Letters*, 311, 316-327. doi:10.1016/j.epsl.2011.09.020
- Collettini, C. and others (2022). Rock and fault rheology explain differences between on fault and distributed seismicity. *Nature Communications*, 13, 5627. doi:10.1038/s41467-022-33373-y
- Bedford, J. D., Faulkner, D. R., and Lapusta, N. (2022). Fault rock heterogeneity can produce fault weakness and reduce fault stability. *Nature Communications*, 13, 326. doi:10.1038/s41467-022-27998-2
- Woo, S., Han, R., and Lee, H. (2024). Fault rock structure-related stiffness contrast explains earthquakes in creeping faults. *Geology*, 52, 700-705. doi:10.1130/g52122.1
- Wibberley, C. A. J. (2002). Hydraulic diffusivity of fault gouge zones and implications for thermal pressurization during seismic slip. *Earth, Planets and Space*, 54, 1153-1171. doi:10.1186/bf03353317
- Aben, F., Doan, M. L., Gratier, J. P., and Renard, F. (2017). High strain rate deformation of porous sandstone and the asymmetry of earthquake damage in shallow fault zones. *Earth and Planetary Science Letters*, 463, 81-91. doi:10.1016/j.epsl.2017.01.016
- Barnhart, W. D., Gold, R. D., and Hollingsworth, J. (2020). Localized fault-zone dilatancy and surface inelasticity of the 2019 Ridgecrest earthquakes. *Nature Geoscience*, 13, 699-704. doi:10.1038/s41561-020-0628-8
- Caniven, Y. and others (2017). Relationships between along-fault heterogeneous normal stress and fault slip patterns during the seismic cycle: Insights from a strike-slip fault laboratory model. *Earth and Planetary Science Letters*, 480, 147-157. doi:10.1016/j.epsl.2017.10.009
- Cooke, M. L. and Beyer, J. L. (2018). Off-Fault Focal Mechanisms Not Representative of Interseismic Fault Loading Suggest Deep Creep on the Northern San Jacinto Fault. *Geophysical Research Letters*, 45, 8976-8984. doi:10.1029/2018gl078932
- Cappa, F. and Rutqvist, J. (2011). Modeling of coupled deformation and permeability evolution during fault reactivation induced by deep underground injection of CO2. *International Journal of Greenhouse Gas Control*, 5, 336-346. doi:10.1016/j.ijggc.2010.08.005
- Cappa, F. and others (2019). Stabilization of fault slip by fluid injection in the laboratory and in situ. *Science Advances*, 5, eaau4065. doi:10.1126/sciadv.aau4065
- Cappa, F., Guglielmi, Y., and De Barros, L. (2022). Transient evolution of permeability and friction in a slowly slipping fault activated by fluid pressurization. *Nature Communications*, 13, 3039. doi:10.1038/s41467-022-30798-3
- Guglielmi, Y. and others (2015). Seismicity triggered by fluid injection–induced aseismic slip. *Science*, 348, 1224-1226. doi:10.1126/science.aab0476
- Bhattacharya, P. and Viesca, R. C. (2019). Fluid-induced aseismic fault slip outpaces pore-fluid migration. *Science*, 364, 464-468. doi:10.1126/science.aaw7354
- Wang, L. and others (2020). Laboratory Study on Fluid-Induced Fault Slip Behavior: The Role of Fluid Pressurization Rate. *Geophysical Research Letters*, 47, e2019GL086627. doi:10.1029/2019gl086627
- Wang, L. and others (2024). Fault roughness controls injection-induced seismicity. *Proceedings of the National Academy of Sciences*, 121, e2310039121. doi:10.1073/pnas.2310039121
- Deng, K., Liu, Y., and Chen, X. (2020). Correlation Between Poroelastic Stress Perturbation and Multidisposal Wells Induced Earthquake Sequence in Cushing, Oklahoma. *Geophysical Research Letters*, 47, e2020GL089366. doi:10.1029/2020gl089366
- Yeck, W. L. and others (2016). Far-field pressurization likely caused one of the largest injection induced earthquakes by reactivating a large preexisting basement fault structure. *Geophysical Research Letters*, 43. doi:10.1002/2016gl070861
- Taira, T., Nayak, A., Brenguier, F., and Manga, M. (2018). Monitoring reservoir response to earthquakes and fluid extraction, Salton Sea geothermal field, California. *Science Advances*, 4, e1701536. doi:10.1126/sciadv.1701536
- Acosta, M. and others (2023). Earthquake Nucleation Characteristics Revealed by Seismicity Response to Seasonal Stress Variations Induced by Gas Production at Groningen. *Geophysical Research Letters*, 50, e2023GL105455. doi:10.1029/2023gl105455

## Surface processes (goSPL coupling)

- Salles, T., Mallard, C., and Zahirovic, S. (2020). gospl: Global Scalable Paleo Landscape Evolution. *Journal of Open Source Software*, 5, 2804. doi:10.21105/joss.02804
- Salles, T., Ding, X., and Brocard, G. (2018). pyBadlands: A framework to simulate sediment transport, landscape dynamics and basin stratigraphic evolution through space and time. *PLOS ONE*, 13, e0195557. doi:10.1371/journal.pone.0195557
- Tucker, G. E. and Hancock, G. R. (2010). Modelling landscape evolution. *Earth Surface Processes and Landforms*, 35, 28-50. doi:10.1002/esp.1952
- Davy, P. and Lague, D. (2009). Fluvial erosion/transport equation of landscape evolution models revisited. *Journal of Geophysical Research: Earth Surface*, 114. doi:10.1029/2008jf001146
- Yuan, X. and others (2019). Linking continental erosion to marine sediment transport and deposition: A new implicit and O(N) method for inverse analysis. *Earth and Planetary Science Letters*, 524, 115728. doi:10.1016/j.epsl.2019.115728
- Yuan, X. P. and others (2022). Thickness of Fluvial Deposits Records Climate Oscillations. *Journal of Geophysical Research: Solid Earth*, 127, e2021JB023510. doi:10.1029/2021jb023510
- Granjeon, D. and Joseph, P. (1999). Concepts and applications of a 3-D multiple lithology, diffusive model in stratigraphic modeling. In *Numerical Experiments in Stratigraphy: Recent Advances in Stratigraphic and Sedimentologic Computer Simulations*, eds. J. W. Harbaugh and others, SEPM Special Publication 62, pp. 197-210. doi:10.2110/pec.99.62.0197
- Murphy, B. P., Johnson, J. P. L., Gasparini, N. M., and Sklar, L. S. (2016). Chemical weathering as a mechanism for the climatic control of bedrock river incision. *Nature*, 532, 223-227. doi:10.1038/nature17449

**From Turcotte and Schubert**

**Core**
- Culling, W. E. H. (1960). Analytical theory of erosion. J. Geol., 68, 336–44. doi:10.1086/626663

**Further**
- Fisk, H. N., McFarlan, E., Kolb, C. R., and Wilbert, L. J. (1954). Sedimentary framework of the modern Mississippi Delta. J. Sediment. Petrol., 24, 76–99. doi:10.1306/d4269661-2b26-11d7-8648000102c1865d
- Vail, P. R., Mitchum, R. M., and Thompson, S. (1978). Seismic stratigraphy and global changes of sea level. In Seismic Stratigraphy: Applications to Hydrocarbon Exploration, ed. C. F. Payton, Memoir 26, Tulsa, OK: American Association of Petroleum Geologists, pp. 83–97. [the e-book edition prints "seal level"; editor initials as printed, check on Crossref] (no DOI)

## Stage 6. Interpreting results against observations

**From Turcotte and Schubert**

**Core**
- Massonnet, D., Rossi, M., Carmona, C., Adragna, F., Peltzer, G., Feigl, K., and Rabaute, T. (1993). The displacement field of the Landers earthquake mapped by radar interferometry. Nature, 364, 138–42. [the e-book edition prints "Feigi" and "Rabauts"] doi:10.1038/364138a0
- Okada, Y. (1992). Internal deformation due to shear and tensile faults in a half-space. Bull. Seismol. Soc. Am., 82, 1018–40. doi:10.1785/bssa0820021018

**Further**
- Feigl, K. L., Agnew, D. C., Bock, Y., Dong, D., Donnellan, A., Hager, B. H., Herring, T. A., Jackson, D. D., Jordan, T. H., King, R. W., Larsen, S., Larson, K. M., Murray, M. H., Shen, Z., and Webb, F. H. (1993). Space geodetic measurement of crustal deformation in Central and Southern California, 1984–1992. J. Geophys. Res., 98, 21,677–712. doi:10.1029/93jb02405
- Hofmann-Wellenhof, B., Lichtenegger, H., and Collins, J. (1997). Global Positioning System: Theory and Practice. Vienna, Austria: Springer, 389 pp. (no DOI)
- Price, E. J. and Sandwell, D. T. (1998). Small-scale deformations associated with the 1992 Landers, California, earthquake mapped by synthetic aperture radar interferometry phase gradients. J. Geophys. Res., 103, 27,001–16. doi:10.1029/98jb01821
- Shen, Z. K., Jackson, D. D., and Ge, B. X. (1996). Crustal deformation across and beyond the Los Angeles basin from geodetic measurements. J. Geophys. Res., 101, 27,957–80. doi:10.1029/96jb02544
