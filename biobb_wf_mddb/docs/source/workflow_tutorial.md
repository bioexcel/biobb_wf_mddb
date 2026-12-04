# MDDB trajectory processing and RMSd per residue tutorial using BioExcel Building Blocks (biobb)
This tutorial aims to illustrate the **basic MDDB workflow**, step by step, using the **BioExcel Building Blocks library (biobb)**: **processing a Molecular Dynamics (MD) trajectory** and **analysing it** with a first analysis, the **RMSd per residue**, which tells how much each residue of the protein moves during the simulation.
***

## Settings

### Biobb modules used

 - [biobb_mddb](https://github.com/bioexcel/biobb_mddb): MDDB workflow building blocks (MddbInputProcessing, MddbRmsdPerResidue).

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
jupyter-notebook biobb_wf_mddb/notebooks/workflow/biobb_wf_mddb_workflow.ipynb
```

***
## Pipeline steps
 1. [Input files](#input)
 2. [Processing input files](#process)
 3. [Running the RMSD per residue analysis](#rmsd-perres)
 4. [Output files](#output)
 5. [Questions & Comments](#questions)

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
  os.chdir('/content/biobb_wf_mddb/biobb_wf_mddb/notebooks/workflow')
```

<a id="input"></a>
## Input files
**Input files** needed:
 - **topology**: A raw topology in any of the supported formats (prmtop, pdb, tpr, top + itp)
 - **trajectory**: A raw trajectory in any of the supported formats (netcdf, mdcrd, dcd, xtc, trr)

The test files are **downloaded** from the [biobb_mddb](https://github.com/bioexcel/biobb_mddb) repository. To use **your own simulation**, just set the paths to your files in the next cell instead.


```python
# Download the raw test files (topology and trajectory) from the biobb_mddb repository
import urllib.request

test_data_url = 'https://github.com/bioexcel/biobb_mddb/raw/master/biobb_mddb/test/data/workflow/'
input_topology_filepath = 'input_topology.top'
input_trajectory_filepath = 'input_trajectory.dcd'
for filename in (input_topology_filepath, input_trajectory_filepath):
    urllib.request.urlretrieve(test_data_url + filename, filename)

# Output processed files
processed_topology_filepath = "topology.prmtop"
processed_trajectory_filepath = "trajectory.xtc"
processed_structure_filepath = "structure.cif"
```

<a id="process"></a>
***
## Processing input files
Before analysing anything, the **raw simulation files** (they come from different MD programs and can have different formats) are converted into a **common set of files** that all the other MDDB tools understand:<br>
- A **topology** (prmtop file): who the atoms are and how they are connected.
- A **structure** (mmCIF file): the first snapshot of the system.
- A **trajectory** (xtc file): all the snapshots (frames) of the simulation.

The building block can also **remove water and ions** (*filter*), **fix periodicity issues** so molecules do not look broken across the box (*image*) and **superimpose all the frames** on a reference so the molecule does not drift or rotate (*fit*). These three clean-up options are switched **off** here because the example trajectory is already clean.
***
**Building Blocks** used:
 - [MddbInputProcessing](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_input_processing) from **biobb_mddb.workflow.mddb_input_processing**
***


```python
# Downloading desired PDB file 
# Import module
from biobb_mddb.workflow.mddb_input_processing import mddb_input_processing

# Create properties dict
prop = {
    'filter': False,
    'image': False,
    'fit': False,
}

#Create and launch bb
mddb_input_processing(
    input_topology_filepath = input_topology_filepath,
    input_trajectory_filepath = input_trajectory_filepath,
    output_topology_filepath = processed_topology_filepath,
    output_trajectory_filepath = processed_trajectory_filepath,
    output_structure_filepath = processed_structure_filepath,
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

<img src='_static/workflow/molstar1.png'></img>

<a id="rmsd-perres"></a>
***
## Running the RMSD per residue analysis
The **RMSd** (Root Mean Square deviation) measures **how far** something has moved from a reference structure. Here it is calculated **separately for each residue**, and summarised with its **average** and **standard deviation** along the trajectory. This way we can know **which residues move the most** during the simulation.
***
**Building Blocks** used:
 - [MddbRmsdPerResidue](https://biobb-mddb.readthedocs.io/en/latest/workflow.html#module-workflow.mddb_rmsd_per_residue) from **biobb_mddb.workflow.mddb_rmsd_per_residue**
***


```python
# Import module
from biobb_mddb.workflow.mddb_rmsd_per_residue import mddb_rmsd_per_residue

# Create prop dict and inputs/outputs
rmsd_perres_results = 'rmsd_perres.json'

# Create and launch bb
mddb_rmsd_per_residue(
    input_topology_filepath = processed_topology_filepath,
    input_trajectory_filepath = processed_trajectory_filepath,
    input_structure_filepath = processed_structure_filepath,
    output_analysis_filepath=rmsd_perres_results)
```

### Visualizing analysis results
Visualize the average **Root Mean Square deviation (RMSd)** of all residues along the trajectory.<br>
**How to read it:** **peaks** are the residues that move the most (typically loops and the ends of the chain), and **low values** the ones that stay close to their reference position (typically the core of the protein). Hover over the line to see the exact values.


```python
import json
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import numpy as np

# Load the analysis data
rmsd_data = None
with open(rmsd_perres_results, 'r') as f:
    data = json.load(f)
    rmsd_data = data['rmsdpr']

fig = go.Figure()

# Calculate average values per residue for the plot
n_frames = len(rmsd_data[0])
average_rmsd_values = [ sum(residue_data) / n_frames for residue_data in rmsd_data ]
residue_indices = list(range(len(rmsd_data)))
fig.add_trace(go.Scatter(
    x=residue_indices,
    y=average_rmsd_values,
    mode='lines',
    name='Average RMSD per residue',
    line=dict(width=1.5)
))

# Update layout
fig.update_layout(
    title='Average RMSD per residue',
    xaxis_title='Residue indices',
    yaxis_title='Average RMSD (Å)',
    hovermode='x unified',
    legend=dict(
        yanchor='top',
        y=0.99,
        xanchor='left',
        x=0.01,
        bgcolor='rgba(255,255,255,0.8)'
    )
)

fig.show()
```

<img src='_static/workflow/plot1.png'></img>

<a id="output"></a>
## Output files

Important **Output files** generated:
 - **processed_topology_filepath** (topology.prmtop): **Final topology** with the filtered atoms.
 - **processed_trajectory_filepath** (trajectory.xtc): **Final trajectory** with the filtered atoms, imaged and fitted.
 - **processed_structure_filepath** (structure.cif): **Final structure** with the filtered atoms, imaged and fitted.

**Analysis** output files generated:
 - **rmsd_perres_results** (rmsd_perres.json): Average and standard deviation of the **Root Mean Square deviation (RMSd)** of every residue along the trajectory.

***
<a id="questions"></a>

## Questions & Comments

Questions, issues, suggestions and comments are really welcome!

* GitHub issues:
    * [https://github.com/bioexcel/biobb](https://github.com/bioexcel/biobb)

* BioExcel forum:
    * [https://ask.bioexcel.eu/c/BioExcel-Building-Blocks-library](https://ask.bioexcel.eu/c/BioExcel-Building-Blocks-library)
