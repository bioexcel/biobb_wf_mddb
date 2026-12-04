# Membrane analysis tutorial using BioExcel Building Blocks (biobb)
This tutorial aims to illustrate how to **characterize a lipid bilayer with an embedded protein** from a Molecular Dynamics (MD) trajectory, step by step, using the **BioExcel Building Blocks library (biobb)** and the **MDDB membrane tools**. The example used is the **envelope (E) protein of SARS-CoV-2 embedded in a POPC membrane**, a simulation downloaded from the **MDDB** database. The analyses answer questions such as: *how is the matter distributed across the membrane?*, *how thick is it?*, *how much space does each lipid take?*, *how ordered are the lipid tails?* and *which protein residues touch the lipids?*
***

## Settings

### Biobb modules used

 - [biobb_mddb](https://github.com/bioexcel/biobb_mddb): MDDB workflow building blocks (MddbInputProcessing, MddbMembraneDensity, MddbMembraneThickness, MddbAreaPerLipid, MddbLipidOrder, MddbLipidInteractions).
 - [biobb_io](https://github.com/bioexcel/biobb_io): Tools to fetch biomolecular data from public databases.

### Auxiliary libraries used

* [jupyter](https://jupyter.org/): Free software, open standards, and web services for interactive computing across all programming languages.
* [molviewspec](https://molstar.org/mol-view-spec/): Python toolkit to describe molecular scenes and display them with the [Mol*](https://molstar.org/) viewer in notebooks.
* [plotly](https://plot.ly/python/offline/): Python interactive graphing library integrated in Jupyter notebooks.

### Conda Installation and Launch

```console
git clone https://github.com/bioexcel/biobb_wf_mddb.git
cd biobb_wf_mddb
conda env create -f conda_env/environment.yml
conda activate biobb_wf_mddb
jupyter-notebook biobb_wf_mddb/notebooks/membrane/biobb_wf_mddb_membrane.ipynb
```

***
## Pipeline steps
 1. [Input parameters](#input)
 2. [Fetching the simulation from MDDB](#fetch)
 3. [Processing input files](#process)
 4. [Membrane density and thickness](#profile)
 5. [Area per lipid](#apl)
 6. [Lipid order parameters](#order)
 7. [Lipid-protein interactions](#linter)
 8. [Output files](#output)
 9. [Questions & Comments](#questions)

***
<img src="https://bioexcel.eu/wp-content/uploads/2019/04/Bioexcell_logo_1080px_transp.png" alt="Bioexcel2 logo"
	title="Bioexcel2 logo" width="400" />
***

## Initializing colab
The cell below is used only in case this notebook is executed via **Google Colab**. This process can take a **few minutes** since **miniforge** is **downloaded** and **installed** first, and then the **conda environment** must be created.


```python
# Only executed when using google colab
import sys
import os
if 'google.colab' in sys.modules:
  !git clone https://github.com/bioexcel/biobb_wf_mddb.git
  !wget https://github.com/conda-forge/miniforge/releases/download/26.1.0-0/Miniforge3-26.1.0-0-Linux-x86_64.sh
  !bash Miniforge3-26.1.0-0-Linux-x86_64.sh -b -p /usr/local/miniforge
  pyver = "%d.%d" % sys.version_info[:2]  # Colab's Python, read when the cell runs
  !/usr/local/miniforge/condabin/mamba create -f biobb_wf_mddb/conda_env/environment.yml python={pyver} -y
  %env PATH=/usr/local/bin:/opt/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin:/tools/node/bin:/tools/google-cloud-sdk/bin:/usr/local/miniforge/envs/biobb_wf_mddb/bin/gromacs_mddb:/usr/local/miniforge/envs/biobb_wf_mddb/bin
  _ = (sys.path.append(f"/usr/local/miniforge/envs/biobb_wf_mddb/lib/python{pyver}/site-packages/"))
  os.chdir('/content/biobb_wf_mddb/biobb_wf_mddb/notebooks/membrane')
```

<a id="input"></a>
## Input parameters
The simulation analysed in this tutorial is **downloaded** from the **MDDB** (Molecular Dynamics Data Bank), the European database of molecular dynamics simulations, which can be browsed in [MDposit](https://mdposit.mddbr.eu). Every simulation in MDDB has an **accession** (e.g. `MD-A001SV`).

**Input parameters** needed:
 - **project_id**: MDDB accession of the simulation (an all-atom simulation of the SARS-CoV-2 E protein in a POPC membrane).
 - **frames**: frames of the trajectory to download, as `start:end:step` (here 1 out of every 100 frames, i.e. 51 frames). Fewer frames make the tutorial **faster**.

Lipids are **identified automatically**. To analyse **another simulation**, just change the accession (and the format of its topology, see the [next step](#fetch)).


```python
# MDDB accession of the simulation and frames to download (start:end:step)
project_id = 'MD-A001SV'
frames = '1:5001:100'

# Raw files downloaded from MDDB
raw_structure_filepath = f'{project_id}_structure.pdb'
raw_trajectory_filepath = f'{project_id}_trajectory.xtc'
raw_topology_filepath = f'{project_id}_topology.tpr'
# Processed files
processed_topology_filepath = 'topology.tpr'
processed_trajectory_filepath = 'trajectory.xtc'
processed_structure_filepath = 'structure.cif'
```

<a id="fetch"></a>
***
## Fetching the simulation from MDDB
Downloading the **simulation** from the **MDDB** database:<br>
- The **structure** (pdb file): the atoms of the system and their coordinates.
- The **trajectory** (xtc file): only the requested **frames**.
- The **topology** (here a **GROMACS tpr** file): the force field parameters of the system, such as the **atom charges** and the **bonds**. It is one of the files of the simulation, so it is requested as an **extra file**. Check the files of other simulations in [MDposit](https://mdposit.mddbr.eu), since some of them have a different topology format (prmtop, tpr, top, psf).

The `mdposit` node is the **global** MDDB entry point: it finds the MDDB node where the simulation is stored.
***
**Building Blocks** used:
 - [MDDB](https://biobb-io.readthedocs.io/en/latest/api.html#module-api.mddb) from **biobb_io.api.mddb**
***


```python
# Downloading the simulation from MDDB
from biobb_io.api.mddb import mddb

prop = {
    'project_id': project_id,
    'node_id': 'mdposit',
    'frames': frames,
    # Extra files of the simulation to download: (file name in MDDB, local path)
    'extra_files': [('topology.tpr', raw_topology_filepath)]
}

mddb(output_top_path=raw_structure_filepath,
     output_trj_path=raw_trajectory_filepath,
     properties=prop)
```

<a id="process"></a>
***
## Processing input files
Before analysing anything, the **raw simulation files** (they come from different MD programs and can have different formats) are converted into a **common set of files** that all the other MDDB tools understand:<br>
- A **topology** (here a GROMACS tpr file): who the atoms are and how they are connected.
- A **structure** (mmCIF file): the first snapshot of the system.
- A **trajectory** (xtc file): all the snapshots (frames) of the simulation.

The building block can also **remove water and ions** (*filter*), **fix periodicity issues** so molecules do not look broken across the box (*image*) and **superimpose all the frames** on a reference so the molecule does not drift or rotate (*fit*). These three clean-up options are switched **off** here because the simulations stored in MDDB have already been processed.

***
**Building Blocks** used:
 - [MddbInputProcessing](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_input_processing) from **biobb_mddb.workflow.mddb_input_processing**
***


```python
from biobb_mddb.workflow.mddb_input_processing import mddb_input_processing

prop = {
    'filter': False,
    'image': False,
    'fit': False,
}

mddb_input_processing(
    input_topology_filepath=raw_topology_filepath,
    input_trajectory_filepath=raw_trajectory_filepath,
    output_topology_filepath=processed_topology_filepath,
    output_trajectory_filepath=processed_trajectory_filepath,
    output_structure_filepath=processed_structure_filepath,
    properties=prop)
```

### Visualizing 3D structure and trajectory
Visualizing the **membrane system** and playing the **trajectory** using **Mol\***.<br>
The trajectory **plays automatically in a loop**. Use the **stop** button at the top left of the viewer to pause it and step through individual frames, and the **mouse** to rotate (left button), zoom (wheel) and move (right button) the system.


```python
# Show trajectory
import subprocess
from pathlib import Path
import molviewspec as mvs

# Number of frames of the processed trajectory (from GROMACS gmx check)
check = subprocess.run(['gmx', 'check', '-f', processed_trajectory_filepath], capture_output=True, text=True)
n_frames = int(next(line.split()[1] for line in check.stderr.splitlines() if line.startswith('Coords')))

builder = mvs.create_builder()
# Processed trajectory coordinates
builder.download(url=processed_trajectory_filepath).parse(format='xtc').coordinates(ref='trajectory')
# Processed structure used as topology
structure = builder.download(url=processed_structure_filepath).parse(format='mmcif').model_structure(coordinates_ref='trajectory', ref='structure')
structure.component(selector='all').representation(type='ball_and_stick').color(custom={
    'molstar_color_theme_name': 'element-symbol',
    # Grey carbons (Mol* colours them by chain by default)
    'molstar_color_theme_params': {'carbonColor': {'name': 'element-symbol', 'params': {}}}
})
# Play the trajectory in a loop (100 ms per frame)
builder.animation(autoplay=True, loop=True).interpolate(
    kind='scalar', target_ref='structure', property='model_index',
    start=0, end=n_frames - 1, discrete=True, duration_ms=n_frames * 100
)
data = {
    processed_structure_filepath: Path(processed_structure_filepath).read_bytes(),
    processed_trajectory_filepath: Path(processed_trajectory_filepath).read_bytes()
}
builder.molstar_notebook(data=data, width='100%', height=600)
```

<img src='_static/membrane/molstar1.png'></img>

<a id="profile"></a>
***
## Membrane density and thickness
Two basic questions about a membrane: **what is where** and **how thick is it**.<br>
- The **density profile** counts how many atoms of each component are found at each height along the **membrane normal** (the z axis). There is one component per **chain** of the structure (here **A**, the protein, and **M**, the membrane lipids) plus the **polar** atoms of the lipid heads.
- The **thickness** is the distance between the **phosphate planes** of the two leaflets, calculated **frame by frame**.
***
**Building Blocks** used:
 - [MddbMembraneDensity](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_membrane_density) from **biobb_mddb.workflow.mddb_membrane_density**
 - [MddbMembraneThickness](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_membrane_thickness) from **biobb_mddb.workflow.mddb_membrane_thickness**
***


```python
from biobb_mddb.workflow.mddb_membrane_density import mddb_membrane_density
from biobb_mddb.workflow.mddb_membrane_thickness import mddb_membrane_thickness

density_results = 'membrane_density.json'
thickness_results = 'membrane_thickness.json'

mddb_membrane_density(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_filepath=density_results)

mddb_membrane_thickness(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_filepath=thickness_results)
```

### Visualizing analysis results
Number density of every component along z, and bilayer thickness along time.<br>
**How to read it:** in the **density profile**, the lipids (**M**) form a wide band that marks where the membrane is, the **polar** curve shows where the lipid heads are (the two surfaces of the bilayer) and the protein (**A**) appears where it is embedded in the membrane. In the **thickness plot**, a flat line means the bilayer keeps its thickness during the simulation.


```python
import json
import plotly.graph_objects as go
from plotly.subplots import make_subplots

with open(density_results) as f:
    density = json.load(f)['data']
with open(thickness_results) as f:
    thickness = json.load(f)['data']

fig = make_subplots(rows=1, cols=2, subplot_titles=('Density profile', 'Membrane thickness'))
for comp in density['comps']:
    fig.add_trace(go.Scatter(x=density['z'], y=comp['number']['dens'], mode='lines', name=comp['name']), row=1, col=1)
fig.add_trace(go.Scatter(x=list(range(len(thickness['thickness']))), y=thickness['thickness'], mode='lines', name='Thickness'), row=1, col=2)
fig.update_xaxes(title_text='z (Å)', row=1, col=1)
fig.update_yaxes(title_text='Number density', row=1, col=1)
fig.update_xaxes(title_text='Frame', row=1, col=2)
fig.update_yaxes(title_text='Thickness (Å)', row=1, col=2)
fig.show()
```

<img src='_static/membrane/plot1.png'></img>

<a id="apl"></a>
***
## Area per lipid
The **area per lipid** is the surface that each lipid occupies in the membrane plane. It is a classical measure of **how packed** the membrane is. It is calculated for **each leaflet** (the two layers of the bilayer) using a **Voronoi tessellation**: the plane is divided into cells, one around each lipid, and the area of each cell is the area of that lipid.
***
**Building Blocks** used:
 - [MddbAreaPerLipid](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_area_per_lipid) from **biobb_mddb.workflow.mddb_area_per_lipid**
***


```python
from biobb_mddb.workflow.mddb_area_per_lipid import mddb_area_per_lipid

apl_results = 'area_per_lipid.json'

mddb_area_per_lipid(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_filepath=apl_results)
```

### Visualizing analysis results
Average area per lipid over the membrane plane, for each leaflet (negative values mean no lipid).<br>
**How to read it:** every point of the map is a position in the membrane plane and its colour is the **area of the lipid** found there. Larger areas mean a **looser** packing (for example, around the protein), smaller areas a **tighter** one.


```python
import json
import plotly.graph_objects as go
from plotly.subplots import make_subplots

with open(apl_results) as f:
    apl = json.load(f)['data']
print(f"Median area per lipid: {apl['median']:.1f} (std {apl['std']:.1f})")

fig = make_subplots(rows=1, cols=2, subplot_titles=('Lower leaflet', 'Upper leaflet'))
fig.add_trace(go.Heatmap(z=apl['lower leaflet'], colorbar=dict(title='Å²')), row=1, col=1)
fig.add_trace(go.Heatmap(z=apl['upper leaflet'], showscale=False), row=1, col=2)
fig.show()
```

```
Median area per lipid: 70.5 (std 35.9)
```

<img src='_static/membrane/plot2.png'></img>

<a id="order"></a>
***
## Lipid order parameters
Lipid tails are not rigid sticks: they wiggle. The **order parameter** measures **how ordered each carbon of the tail is**, that is, how aligned it stays with the membrane normal. It is a way to know **how fluid or rigid** the membrane is.
***
**Building Blocks** used:
 - [MddbLipidOrder](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_lipid_order) from **biobb_mddb.workflow.mddb_lipid_order**
***


```python
from biobb_mddb.workflow.mddb_lipid_order import mddb_lipid_order

order_results = 'lipid_order.json'

mddb_lipid_order(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_filepath=order_results)
```

### Visualizing analysis results
Order parameter of each tail carbon, per lipid type and chain.<br>
**How to read it:** the **further from 0** the value is (in absolute value), the more **ordered (rigid)** that part of the tail is, while values **close to 0** mean a **disordered (fluid)** region. Usually the order is highest in the first carbons of the tail and **decreases towards its end**, which is the most flexible part.
Lipids are labelled by their **InChIKey** (a unique identifier of the molecule), not by their residue name.


```python
import json
import plotly.graph_objects as go
from plotly.subplots import make_subplots

with open(order_results) as f:
    order = json.load(f)['data']

fig = go.Figure()
for lipid, chains in order.items():
    for chain, values in chains.items():
        fig.add_trace(go.Scatter(x=values['atoms'], y=values['avg'], mode='lines+markers', name=f'{lipid} chain {chain}',
                                 error_y=dict(type='data', array=values['std'], visible=True)))
fig.update_layout(title='Lipid order parameters', xaxis_title='Atom', yaxis_title='Order parameter')
fig.show()
```

<img src='_static/membrane/plot3.png'></img>

<a id="linter"></a>
***
## Lipid-protein interactions
How does the protein **feel** the membrane? This step calculates, for each protein residue, the **fraction of frames** in which it is **in contact** with the **head** (polar part) or with the **tail** (hydrophobic part) of the lipids.
***
**Building Blocks** used:
 - [MddbLipidInteractions](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_lipid_interactions) from **biobb_mddb.workflow.mddb_lipid_interactions**
***


```python
from biobb_mddb.workflow.mddb_lipid_interactions import mddb_lipid_interactions

linter_results = 'lipid_interactions.json'

mddb_lipid_interactions(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_filepath=linter_results)
```

### Visualizing analysis results
Contact frequency of the residues interacting with lipid heads and tails.<br>
**How to read it:** a value of **1** means the residue is **always** in contact with the lipids and **0** that it **never** is. Residues in contact with the **tails** are buried in the membrane core, while those touching the **heads** are at the membrane surface.
Lipids are labelled by their **InChIKey** (a unique identifier of the molecule), not by their residue name.


```python
import json
import plotly.graph_objects as go
from plotly.subplots import make_subplots

with open(linter_results) as f:
    linter = json.load(f)['data']

fig = go.Figure()
for lipid, parts in linter.items():
    if lipid == 'residue_indices':
        continue
    for part, values in parts.items():
        fig.add_trace(go.Bar(x=[str(r) for r in linter['residue_indices']], y=values, name=f'{lipid} {part}'))
fig.update_layout(title='Lipid-protein contacts', barmode='group', xaxis_title='Residue index', yaxis_title='Fraction of frames')
fig.show()
```

<img src='_static/membrane/plot4.png'></img>

<a id="output"></a>
## Output files

Important **Output files** generated:
 - **raw_structure_filepath**, **raw_trajectory_filepath** and **raw_topology_filepath** (`<project_id>_structure.pdb`, `<project_id>_trajectory.xtc`, `<project_id>_topology.<format>`): **Simulation files** downloaded from MDDB.
 - **processed_topology_filepath** (topology.tpr), **processed_trajectory_filepath** (trajectory.xtc), **processed_structure_filepath** (structure.cif): **Processed system** (topology, trajectory and structure) used by all the analyses.

**Analysis** output files generated:
 - **density_results** (membrane_density.json): **Density profile** along z of every component.
 - **thickness_results** (membrane_thickness.json): **Bilayer thickness** along time.
 - **apl_results** (area_per_lipid.json): **Area per lipid** map of each leaflet.
 - **order_results** (lipid_order.json): **Order parameters** of the lipid acyl chains.
 - **linter_results** (lipid_interactions.json): **Lipid-protein contact** frequencies per residue.

***
<a id="questions"></a>

## Questions & Comments

Questions, issues, suggestions and comments are really welcome!

* GitHub issues:
    * [https://github.com/bioexcel/biobb](https://github.com/bioexcel/biobb)

* BioExcel forum:
    * [https://ask.bioexcel.eu/c/BioExcel-Building-Blocks-library](https://ask.bioexcel.eu/c/BioExcel-Building-Blocks-library)
