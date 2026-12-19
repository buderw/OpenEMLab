# CAD body cooling

Install the optional Gmsh Python binding (`python -m pip install gmsh==4.15.2`) and its runtime libraries. Run `python -m emlab mcad examples/mcad.json -o runs/mcad` from the project root. The [STEP example](../examples/mcad.step) is a synthetic drilled plate. Replace the file with [the IGES fixture](../examples/mcad.iges) to try a six-face rectangular shell. Both were generated using Gmsh's OpenCASCADE kernel.

The importer requests millimeters and accepts one solid or a surface set that sews to one closed solid. Inspect volume and dimensions before assigning power. Open shells, disconnected solids and assemblies are outside scope. The solve uses the same linear tetrahedral steady conduction kernel as [assembly3d](ASSEMBLY3D.md), with one isotropic material and uniform heating per volume. Ambient convection applies to every exterior face including enclosed cavities. There is no explicit fluid domain or radiation.

Set pitch_mm for the global mesh target and add spherical regions in refine using center_mm, radius_mm and a smaller pitch_mm. Mesh targets are approximate. OpenCASCADE volume and linear mesh volume can differ on curved faces. Resolve thin features with local refinement and repeat at smaller pitches. The solver rejects volume error above 5% and meshes above 60000 tetrahedra.

Inspect assembly.vtu for the volume mesh and surface.vtu for the outward oriented boundary mesh. Both carry nodal temperatures in Celsius and coordinates in millimeters. The [regression checks](../tests/test_mcad.py) cover volume, exposed area, orientation, thermal balance and refinement.

## Active SOLIDWORKS part

With a caller-owned late-bound pywin32 SOLIDWORKS session on Windows, call `mcad.active_part(app, path_to_sldprt, settings, new_folder)`. Supply the thermal settings above without file. The adapter checks the expected active part and refuses partial selections. It requests a silent [SaveAs3 STEP export](https://help.solidworks.com/2026/english/api/sldworksapi/SolidWorks.Interop.sldworks~SolidWorks.Interop.sldworks.IModelDocExtension~SaveAs3.html) and passes the exported geometry to the same thermal solver. Use a clean saved part and verify units and active configuration. The output folder will contain the full STEP geometry.

This path requires installed SOLIDWORKS, pywin32 and Gmsh. It does not decode binary parts independently. Tests substitute the session and perform real meshing on synthetic STEP output. Live COM behavior and application-specific save hooks remain unverified.
