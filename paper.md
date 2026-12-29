---
title: 'Musubi: Octree based Lattice-Boltzmann solver for multi-physics'
tags:
  - Fortran
  - fluid dynamics
  - Lattice-Boltzmann method
  - Maxwell-Stefan equations
  - particle transport
  - distributed parallelism
authors:
  - name:
      given-names: Kannan
      surname: Masilamani
    orcid: 0000-0002-3640-2154
    affiliation: 1 # (Multiple affiliations must be quoted)
  - name:
      given-names: Gregorio Gerardo
      surname: Spinelli
    orcid: 0000-0001-6578-2494
    affiliation: 2
  - name:
      given-names: Kartik
      surname: Jain
    orcid: 0000-0002-6540-9304
    affiliation: 3
  - name:
      given-names: Manuel
      surname: Hasert
    affiliation: 4
  - name:
      given-names: Harald
      surname: Klimach
    orcid: 0000-0002-6054-5681
    corresponding: true # (This is how to denote the corresponding author)
    affiliation: 1
affiliations:
 - name: Deutsches Zentrum für Luft- und Raumfahrt e. V. (DLR)
   index: 1
   ror: 04bwf3e34
 - name: MBDA (Germany)
   index: 2
   ror: 05nz79105
 - name: University of Twente
   index: 3
   ror: 006hf6230
 - name: Festo (Germany)
   index: 4
   ror: 03ga8q162
date: 28 November 2025
bibliography: paper.bib
---

# Summary

Musubi is a multi-level, parallel lattice Boltzmann solver and part of the
"Adaptable Poly-Engineering Simulator" (APES) suite [@APES].
It is working on an octree mesh that is linearized by a (Morton) space-filling curve [@Sagan:1994]
and uses efficient data structures allowing for adaptive, distributed parallel simulations.

Musubi is designed to deal with huge meshes (billions of lattices) and complex geometries
on large computing systems efficiently.
It can be used for a wide range of application areas from electrodialysis [@Masilamani:2020]
over biomedical problems [@Jain:2016] and aero-dynamic setups [@Spinelli:2024] to aero-acoustic
simulations [@Hasert:2013].

It is written in Fortran, requiring a compiler that provides at least the Fortran 2003 standard.
Parallel execution is achieved via the Message Passing Interface (MPI) of which at least the
MPI-3 standard [@MPI3:2012] is required to support non-blocking collectives.


# Statement of need

Highly resolved fluid simulations are an integral part in many scientifc application areas.
Due to the nonlinearity and the large amount of degrees of freedom to consider in these
problems, these simulations require significant computational resources, which typically
are only available in distributed parallel systems.
Musubi implements the lattice Boltzmann method (LBM) with a Message Passing Interface
(MPI) parallelization and a fully distributed handling of the data, avoiding
bottlenecks on individual processors and enabling the scaling of the simulation to
hundreds of thousands of MPI processes.
Musubi is utilized to solve flow problems in the ultrasound simulator PROTEUS developed at
the University of Twente [@Blanken:2025].


# The lattice Boltzmann method

The lattice Boltzmann method [@Krueger:2016] employs ideas of cellular automata and can be
represented at its core as a basic two step algorithm.
The state of the fluid is represented by particle density functions (PDF) of a discrete
velocity field.
These PDFs reside on the lattices and are exchanged along the discrete velocity directions.
The two steps of the algorithm are the streaming of the PDF information along
velocity directions, followed by the so-called collision, computing a new
PDF on each lattice.
This modeling with discrete velocities also allows for a straight forward handling of
complicated wall boundaries, as a simple line intersection with the wall geometry
can be used to accurately model the surface.
Due to these properties the method has gained popularity in the field of computational
fluid dynamics over the last decades.


# State of the field

There is a wide range of computational fluid dynamic methods, of which the lattice Boltzmann
method represents an attractive option, due to its low number of operations and straight
forward explicit implementation.

Other Open Source solvers that utilize this method are, for example, Palabos [@Palabos2020],
OpenLB [@olbPaper2021], waLBerla [@BAUER2021478] and VirtualFluids [@Geier:2025].
They all aim at scale-resolved simulations of fluids.
Musubi was developed (since 2011) in parallel or predated some of those projects
due to a ground-up orientation to make use of octree meshes on massively parallel computing systems
with a dedicated mesh format that allows for a distributed parallel reading from the file
system.
This approach allows for an automated multi-level mesh generation and avoids parallelisation
bottlenecks between the mesh generation step and the simulation.

A specific domain that is addressed in Musubi and not covered by other Open Source LBM solvers,
is the simulation of the Maxwell-Stefan equation for multiple species [@Masilamani:2017] as needed
in diffusion processes that appear for example in electrodialysis applications.


# Software design

Musubi implements the lattice Boltzmann method in the form of kernels that can be
run on individual refinement levels of an octree mesh.
It is developed within the APES-Suite [@Klimach:2014] of simulation tools revolving around a central
Treelm library [@Klimach:2012vi] that provides the handling of this octree mesh on distributed
parallel systems.
This central part is implemented in a separate library, shared by the different
tools in the framework.
Though there still is a tight development dependency that is expressed by the use
of git submodules.

The dedicated meshing tool Seeder [@Harlacher:2012] provides this octree mesh in a format that
enables the distributed parallel reading of mesh partitions by all processes.
The interpolation and transformation between the involved levels for the local
refinement are separated from the kernel, allowing for an implementation of the
respective methods without encumberment by the interpolation between the different
resolutions.
This method was described in detail in [@hasert:2013jc] and enables the rapid
implementation of new numerical kernels.
There are various collision schemes implemented (BGK, MRT, HRR, Cumulants) [@Spinelli:2023],
which can be used on a range of stencil configurations (discrete velocity directions).
It is also possible to consider the transport of particles [@Vlogman:2025] and passive
scalars in the flow.

The application is designed towards deployment on a wide range of high-performance
computing systems.
To facilitate this, Musubi is designed with a minimal set of dependencies allowing for deployment
on a varity of supercomputing systems ranging from IBM's BlueGene to NEC's SX vector systems [@Qi:2016].
As user interface in this environment, the scripting language Lua [@Ierusalimschy:2016] is chosen,
which allows for a flexible configuration of simulation setups but does not introduce complicated
dependencies, as Lua is implemented in standard ANSI C and is compiled along with the
project.


# Brief scaling analysis

We include here a brief look at the overall parallel efficiency with MPI-only
computation on a fully periodic cubical setup with a power of 8 number of cells in the domain.
The setup and raw data can be found in `mus/examples/joss_scaling`.
In the strong scaling analysis a domain of 134 217 728 cells is run on 1 to 64
compute nodes of [CARO](https://www.top500.org/system/180038/), which is the DLR compute system 
provided by NEC and utilizing two AMD EPYC 7702 64C 2GHz processors on each node.
For the analysis 128 MPI processes per node were used.
As there is always the full neighborhood in the periodic cube of the setup, this
represents in some sense a worst case, but is a very simple setup to run.

![Strong and weak scaling efficiencies on CARO with simple full cube setup.](parallel-efficiency.png)

In the weak scaling analysis the domain was increased accordingly with the number of
nodes to up to 8 589 934 592 cells on 64 nodes.
The parallel efficiency here is computed by using the performance metric of million
lattice updates per second (MLUPS) per node and putting it in relation to the performance
achieved on a single node.
A more detailed analysis [@Huismann:2026] and investigations for older versions on
older systems can be found in the literature [@Qi:2016].

# Research impact statement

Musubi has been successfully deployed in the simulation of scale-resolved fluid
problems for a variety of problems.
Originally, a main funding source for the software was the German HISEEM project that
aimed at the investigation of effective electrodialysis processes for seawater
desalination [@Johannink:2015].
Another main focus in the development is put on biomedical application [@JainCaF:2016],
which was originally supported by the European THROMBUS project [@Zimny:2013].
In the biodmedical domain Musubi now is also used as the fluid simulation tool in
the ultrasound simulator PROTEUS developed at the University of Twente [@Blanken:2025].

While the two aforementioned application domains primarily are concerned with
the simulation of liquids, there are also applications to gaseous fluids,
for example in the simulation of human upper airway aerodynamics [@Hebbink:2022].
Musubi's application extends beyond these domains and has been used in
general aerodynamic simulations [@Spinelli:2024], aswell as in the domain of
aero-acoustics [@Qi:2015], where the resolution of multiple spatial scales plays an
important role.
The distributed handling of octree meshes is well suited in these settings as
it allows for the resolution of the scales that need to be resolved.


# AI usage disclosure

No generative AI tools were used in the development of this software, the writing of this
manuscript, or the preparation of supporting materials.


# Acknowledgements

This software has been written by many people over the years.
The individual authors can be found in each file with the respective copyright
statement.
Not appearing in those lists of authors is Sabine Roller, who enabled the development
of this software in the first place and we are very grateful for this possibility.
We especially thank our fellow contributors to this code basis Jiaxing Qi [@Qi:2017],
Jens Zudrop [@Zudrop:2015], Simon Zimny [@Zimny:2015], Peter Vitt, Jana Gericke,
Tristan Vlogman, Mengyu Wang and many students.
Further, we thank Christian Siebert, who advised us on parallel algorithms and data structures.
The development of Musubi was partially funded by the German Federal Ministry of Education and Research
(Bundesministerium für Bildung und Forschung, BMBF) in the framework of the HPC software initiative in
the project HISEEM, by the European Commission in the Seventh Framework Programme in the area of
Virtual Physiological Human (THROMBUS project, ICT-2009.5.3, project reference 269966), by the
German Research School of Simulation Sciences, the University of Siegen, the University of Twente
and the German Aerospace Center, DLR.
We are grateful for the computing time provided by LRZ in Munich and by HLRS in Stuttgart who
also contributed performance evaluations within the POP project.

# References
