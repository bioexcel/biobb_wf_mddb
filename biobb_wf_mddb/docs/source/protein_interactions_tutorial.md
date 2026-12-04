# Protein interactions and surface tutorial using BioExcel Building Blocks (biobb)
This tutorial aims to illustrate how to **study the interaction between two proteins** and the **protein surface** from a Molecular Dynamics (MD) trajectory, step by step, using the **BioExcel Building Blocks library (biobb)** and the **MDDB tools**. The example used is the **papain-like protease (PLpro) of SARS-CoV bound to ubiquitin** (PDB code [4M0W](https://www.rcsb.org/structure/4M0W)), a simulation downloaded from the **MDDB** database. First, the simulation files are processed, and then the following questions are answered: *how far are the two proteins from each other?*, *which hydrogen bonds hold them together?*, *how strong is their interaction energy?* and *which residues are exposed to the solvent?*
***

## Settings

### Biobb modules used

 - [biobb_mddb](https://github.com/bioexcel/biobb_mddb): MDDB workflow building blocks (MddbInputProcessing, MddbDistancePerResidue, MddbHydrogenBonds, MddbEnergies, MddbSasa).
 - [biobb_io](https://github.com/bioexcel/biobb_io): Tools to fetch biomolecular data from public databases.

### Auxiliary libraries used

* [jupyter](https://jupyter.org/): Free software, open standards, and web services for interactive computing across all programming languages.
* [molviewspec](https://molstar.org/mol-view-spec/): Python toolkit to describe molecular scenes and display them with the [Mol*](https://molstar.org/) viewer in notebooks.
* [plotly](https://plot.ly/python/offline/): Python interactive graphing library integrated in Jupyter notebooks.
* [MDAnalysis](https://www.mdanalysis.org/): Python library to analyze molecular dynamics trajectories (used to measure the most stable hydrogen bond).

### Conda Installation and Launch

```console
git clone https://github.com/bioexcel/biobb_wf_mddb.git
cd biobb_wf_mddb
conda env create -f conda_env/environment.yml
conda activate biobb_wf_mddb
jupyter-notebook biobb_wf_mddb/notebooks/protein_interactions/biobb_wf_mddb_protein_interactions.ipynb
```

***
## Pipeline steps
 1. [Input parameters](#input)
 2. [Fetching the simulation from MDDB](#fetch)
 3. [Processing input files](#process)
 4. [Inter-domain distances](#dist)
 5. [Hydrogen bonds](#hbonds)
 6. [Interaction energies](#energies)
 7. [Solvent accessible surface](#sasa)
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
  os.chdir('/content/biobb_wf_mddb/biobb_wf_mddb/notebooks/protein_interactions')
```

<a id="input"></a>
## Input parameters
The simulation analysed in this tutorial is **downloaded** from the **MDDB** (Molecular Dynamics Data Bank), the European database of molecular dynamics simulations, which can be browsed in [MDposit](https://mdposit.mddbr.eu). Every simulation in MDDB has an **accession** (e.g. `MD-A003FT`).

**Input parameters** needed:
 - **project_id**: MDDB accession of the simulation (the SARS-CoV papain-like protease bound to ubiquitin, from the DynaRepo dataset).
 - **frames**: frames of the trajectory to download, as `start:end:step` (here 1 out of every 50 frames, i.e. 101 frames). Fewer frames make the tutorial **faster**.

To analyse **another simulation**, just change the accession (and the format of its topology, see the [next step](#fetch)).


```python
# MDDB accession of the simulation and frames to download (start:end:step)
project_id = 'MD-A003FT'
frames = '1:5001:50'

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
Visualizing the processed **structure** and playing the processed **trajectory** using **Mol\***.<br>
The trajectory **plays automatically in a loop**. Use the **stop** button at the top left of the viewer to pause it and step through individual frames, and the **mouse** to rotate (left button), zoom (wheel) and move (right button) the molecule.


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
# Protein cartoon coloured by chain
structure.component(selector='protein').representation(type='cartoon').color(custom={'molstar_color_theme_name': 'chain-id'})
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

<img src='_static/protein_interactions/molstar1.png'></img>

### Defining the interaction
The interaction between the two proteins is defined by a **name**, the **two agents** that interact (here **PLpro** and **ubiquitin**) and a **selection** for each of them, written with the [VMD selection language](https://www.ks.uiuc.edu/Research/vmd/vmd-1.9.2/ug/node193.html) (here PLpro is chain A and ubiquitin is chain B). The same definition is used by all the interaction analyses below.<br>
To study **other regions** of your system, just edit the selections (e.g. `chain A and resid 1 to 100`).


```python
# Interaction between PLpro (chain A) and ubiquitin (chain B)
interactions = [{
    'name': 'PLpro-ubiquitin interaction',
    'agent_1': 'PLpro', 'selection_1': 'chain A',
    'agent_2': 'Ubiquitin', 'selection_2': 'chain B'
}]
```

<a id="dist"></a>
***
## Inter-domain distances
Calculate the **distance between every pair of residues** of the two proteins and summarise it, along the trajectory, with its **mean** and **standard deviation**. It is a simple way to find **which residues are close** to the other protein.
***
**Building Blocks** used:
 - [MddbDistancePerResidue](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_distance_per_residue) from **biobb_mddb.workflow.mddb_distance_per_residue**
***


```python
from biobb_mddb.workflow.mddb_distance_per_residue import mddb_distance_per_residue

dist_results = 'distance_per_residue.zip'

mddb_distance_per_residue(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_zip_path=dist_results,
    properties={'interactions': interactions})
```

### Visualizing analysis results
Mean distance between every residue of PLpro (rows) and ubiquitin (columns).<br>
**How to read it:** every cell is a pair of residues and its colour is the **mean distance** between them in Å. The **lowest values** mark the residues that are **in contact** across the two proteins, i.e. the **interface**.


```python
import json
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import zipfile

with zipfile.ZipFile(dist_results) as z:
    dist = json.load(z.open('mda.dist_perres_00.json'))

fig = go.Figure(go.Heatmap(z=dist['means'], colorbar=dict(title='Å')))
fig.update_layout(title=f"Mean distance: {dist['name']}", xaxis_title='Residue (agent 2)', yaxis_title='Residue (agent 1)')
fig.show()
```

<img src='_static/protein_interactions/plot1.png'></img>

<a id="hbonds"></a>
***
## Hydrogen bonds
**Hydrogen bonds** are one of the main interactions holding two proteins together. This step finds the hydrogen bonds **between the two proteins** and calculates the **fraction of frames (occupancy)** where each one is formed. A bond present in most of the frames is a **stable** one.
***
**Building Blocks** used:
 - [MddbHydrogenBonds](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_hydrogen_bonds) from **biobb_mddb.workflow.mddb_hydrogen_bonds**
***


```python
from biobb_mddb.workflow.mddb_hydrogen_bonds import mddb_hydrogen_bonds

hbonds_results = 'hydrogen_bonds.zip'

mddb_hydrogen_bonds(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_zip_path=hbonds_results,
    properties={'interactions': interactions})
```

### Visualizing analysis results
Occupancy of the 20 most frequent hydrogen bonds (donor/acceptor atom indices).<br>
**How to read it:** each bar is a hydrogen bond, named by the **index of its donor and acceptor atoms**, and its height is the **percentage of the simulation** in which it exists.


```python
import json
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import zipfile
import numpy as np

with zipfile.ZipFile(hbonds_results) as z:
    hb = json.load(z.open('mda.hbonds_00.json'))

bonds = sorted(zip(hb['hbonds'], hb['donors'], hb['acceptors']), reverse=True)[:20]
fig = go.Figure(go.Bar(x=[f'{d}-{a}' for _, d, a in bonds], y=[100 * occ for occ, _, _ in bonds]))
fig.update_layout(title='Most frequent hydrogen bonds', xaxis_title='Donor - acceptor (atom index)', yaxis_title='Occupancy (%)')
fig.show()
```

<img src='_static/protein_interactions/plot2.png'></img>

### Most stable hydrogen bond
Pick the hydrogen bond with the highest occupancy and show it in 3D: its residues are **highlighted**, the camera is **focused** on them and the **distance** (donor-acceptor) and **angle** (donor-hydrogen-acceptor) are drawn on the structure. The same distance and angle are also calculated along the trajectory.<br>
**Why these two values?** A good hydrogen bond has a **short distance** (around 3 Å or less) and an angle **close to 180°**.


```python
from pathlib import Path
import MDAnalysis as mda
import molviewspec as mvs
from MDAnalysis.lib.distances import calc_angles

# Most stable hydrogen bond (highest occupancy)
best = max(range(len(hb['hbonds'])), key=lambda i: hb['hbonds'][i])
donor, hydrogen, acceptor = hb['donors'][best], hb['hydrogens'][best], hb['acceptors'][best]
print(f"Most stable hydrogen bond: donor {donor} - hydrogen {hydrogen} ... acceptor {acceptor} "
      f"(present in {100 * hb['hbonds'][best]:.0f}% of the frames)")

# Distance and angle along the trajectory
u = mda.Universe(processed_structure_filepath, processed_trajectory_filepath)
dist, angle = [], []
for ts in u.trajectory:
    d, h, a = u.atoms[donor].position, u.atoms[hydrogen].position, u.atoms[acceptor].position
    dist.append(((d - a) ** 2).sum() ** 0.5)
    angle.append(float(np.degrees(calc_angles(d[None], h[None], a[None], box=None)[0])))
print(f"Donor-acceptor distance: {np.mean(dist):.2f} +- {np.std(dist):.2f} Å")
print(f"Donor-hydrogen-acceptor angle: {np.mean(angle):.1f} +- {np.std(angle):.1f} degrees")

# 3D view: interacting residues, hydrogen bond atoms, distance and angle
residues = [mvs.ComponentExpression(auth_asym_id=atom.chainID, auth_seq_id=int(atom.resid)) for atom in u.atoms[[donor, acceptor]]]
donor_atom, hydrogen_atom, acceptor_atom = [mvs.ComponentExpression(atom_index=int(index)) for index in (donor, hydrogen, acceptor)]
builder = mvs.create_builder()
structure = builder.download(url=processed_structure_filepath).parse(format='mmcif').model_structure()
structure.component(selector='protein').representation(type='cartoon').color(color='lightgrey').opacity(opacity=0.5)
# Focus the camera on the interacting residues, leaving some room around them
interacting = structure.component(selector=residues)
interacting.focus(radius_extent=3)
interacting.representation(type='ball_and_stick', size_factor=0.5).color(custom={
    'molstar_color_theme_name': 'element-symbol',
    # Grey carbons (Mol* colours them by chain by default)
    'molstar_color_theme_params': {'carbonColor': {'name': 'element-symbol', 'params': {}}}
})
structure.component(selector=[donor_atom, hydrogen_atom, acceptor_atom]).representation(type='ball_and_stick', size_factor=0.8).color(color='orange')
# Donor-acceptor distance (red) and donor-hydrogen-acceptor angle (green)
structure.primitives(label_color='black').distance(start=donor_atom, end=acceptor_atom, color='red', radius=0.05, label_size=0.8)
structure.primitives(label_color='black').angle(a=donor_atom, b=hydrogen_atom, c=acceptor_atom, color='green', label_size=0.8)
builder.molstar_notebook(data={processed_structure_filepath: Path(processed_structure_filepath).read_bytes()}, width='100%', height=600)
```

```
Most stable hydrogen bond: donor 1741 - hydrogen 1742 ... acceptor 6172 (present in 98% of the frames)
Donor-acceptor distance: 2.67 +- 0.13 Å
Donor-hydrogen-acceptor angle: 162.9 +- 8.7 degrees
```

<img src='_static/protein_interactions/molstar2.png'></img>

<a id="energies"></a>
***
## Interaction energies
How **strongly** do the two proteins interact? This step calculates the **interaction energy** of each protein against the other one, split into its two components: **van der Waals** (short-range attraction/repulsion) and **electrostatic** (attraction/repulsion between charges). The `gridfree` engine is used, which does not need the CMIP binary.
***
**Building Blocks** used:
 - [MddbEnergies](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_energies) from **biobb_mddb.workflow.mddb_energies**
***


```python
from biobb_mddb.workflow.mddb_energies import mddb_energies

energies_results = 'energies.zip'

mddb_energies(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_zip_path=energies_results,
    properties={'interactions': interactions, 'energies_engine': 'gridfree'})
```

### Visualizing analysis results
Mean interaction energy of every atom of PLpro with ubiquitin (van der Waals and electrostatic).<br>
**How to read it:** **negative** values are **favourable** (attractive) interactions and **positive** values are **unfavourable** (repulsive) ones. The atoms with the **most negative energies** are the ones contributing the most to keep the two proteins together.


```python
import json
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import zipfile

with zipfile.ZipFile(energies_results) as z:
    en = json.load(z.open('mda.energies_00.json'))['agent1']

fig = go.Figure()
fig.add_trace(go.Scatter(y=en['vdw'], mode='lines', name='van der Waals'))
fig.add_trace(go.Scatter(y=en['es'], mode='lines', name='Electrostatic'))
fig.update_layout(title='Interaction energy of agent 1 with agent 2', xaxis_title='Atom (agent 1)', yaxis_title='Energy (kcal/mol)')
fig.show()
```

<img src='_static/protein_interactions/plot3.png'></img>

<a id="sasa"></a>
***
## Solvent accessible surface
The **solvent accessible surface area (SASA)** is the area of each residue that a **water molecule can reach**. It tells us **which residues are buried** inside the protein and **which are exposed** to the solvent, and how this changes during the simulation.
***
**Building Blocks** used:
 - [MddbSasa](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_sasa) from **biobb_mddb.workflow.mddb_sasa**
***


```python
from biobb_mddb.workflow.mddb_sasa import mddb_sasa

sasa_results = 'sasa.json'

mddb_sasa(
    input_topology_filepath=processed_topology_filepath,
    input_structure_filepath=processed_structure_filepath,
    input_trajectory_filepath=processed_trajectory_filepath,
    output_analysis_filepath=sasa_results)
```

### Visualizing analysis results
Mean SASA per residue with its standard deviation.<br>
**How to read it:** **high** values are residues **exposed** to the solvent and **low** values are **buried** ones. The standard deviation tells how much that exposure changes along the simulation.


```python
import json
import plotly.graph_objects as go
from plotly.subplots import make_subplots

with open(sasa_results) as f:
    sasa_data = json.load(f)

x = list(range(len(sasa_data['means'])))
fig = go.Figure(go.Scatter(x=x, y=sasa_data['means'], mode='lines', name='Mean SASA',
                           error_y=dict(type='data', array=sasa_data['stdvs'], visible=True, thickness=0.5)))
fig.update_layout(title='SASA per residue', xaxis_title='Residue index', yaxis_title='SASA (Å²)')
fig.show()
```

<img src='_static/protein_interactions/plot4.png'></img>

### SASA mapped on the structure
Every residue of the structure is coloured by its mean SASA, from **blue (buried)** to **red (exposed to the solvent)**.<br>
It is the same information as in the plot above, but **directly on the 3D structure**.


```python
from pathlib import Path
import MDAnalysis as mda
import molviewspec as mvs
from plotly.colors import sample_colorscale

u = mda.Universe(processed_structure_filepath)
residues = u.select_atoms('protein').residues
means = sasa_data['means']
low, high = min(means), max(means)

def to_hex(rgb):
    return '#%02x%02x%02x' % tuple(int(float(c)) for c in rgb[4:-1].split(','))

print(f"SASA from {low:.1f} Å² (blue, buried) to {high:.1f} Å² (red, exposed)")
builder = mvs.create_builder()
structure = builder.download(url=processed_structure_filepath).parse(format='mmcif').model_structure()
cartoon = structure.component(selector='protein').representation(type='cartoon')
surface = structure.component(selector='protein').representation(type='surface')
# One colour per residue, from the normalized SASA
for residue, value in zip(residues, means):
    color = to_hex(sample_colorscale('RdYlBu_r', (value - low) / (high - low))[0])
    selector = mvs.ComponentExpression(auth_asym_id=residue.atoms[0].chainID, auth_seq_id=int(residue.resid))
    cartoon.color(color=color, selector=selector)
    surface.color(color=color, selector=selector)
surface.opacity(opacity=0.3)
builder.molstar_notebook(data={processed_structure_filepath: Path(processed_structure_filepath).read_bytes()}, width='100%', height=600)
```

```
SASA from 0.0 Å² (blue, buried) to 13.7 Å² (red, exposed)
```

<img src='_static/protein_interactions/molstar3.png'></img>

<a id="output"></a>
## Output files

Important **Output files** generated:
 - **raw_structure_filepath**, **raw_trajectory_filepath** and **raw_topology_filepath** (`<project_id>_structure.pdb`, `<project_id>_trajectory.xtc`, `<project_id>_topology.<format>`): **Simulation files** downloaded from MDDB.
 - **processed_topology_filepath** (topology.tpr), **processed_trajectory_filepath** (trajectory.xtc), **processed_structure_filepath** (structure.cif): **Processed system** (topology, trajectory and structure) used by all the analyses.

**Analysis** output files generated:
 - **dist_results** (distance_per_residue.zip): **Mean and standard deviation of the distance** of every residue pair across the two proteins.
 - **hbonds_results** (hydrogen_bonds.zip): **Hydrogen bonds** between the two proteins and their occupancy.
 - **energies_results** (energies.zip): **Interaction energies** (van der Waals and electrostatic) per atom.
 - **sasa_results** (sasa.json): **SASA** per residue along time.

***
<a id="questions"></a>

## Questions & Comments

Questions, issues, suggestions and comments are really welcome!

* GitHub issues:
    * [https://github.com/bioexcel/biobb](https://github.com/bioexcel/biobb)

* BioExcel forum:
    * [https://ask.bioexcel.eu/c/BioExcel-Building-Blocks-library](https://ask.bioexcel.eu/c/BioExcel-Building-Blocks-library)
