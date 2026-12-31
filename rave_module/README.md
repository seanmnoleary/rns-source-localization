# ICA source localization in the RAVE dashboard (Docker)

The source localization as a module of the [RAVE](https://rave.wiki) dashboard, packaged as a Docker image. It opens in a web
browser and works on patients that have already been preprocessed in RAVE. The image holds R, RAVE, MNE-Python and OpenMEEG.
It contains no patient data.

The image is on Docker Hub as
[seanmnoleary/rave-source-localization](https://hub.docker.com/r/seanmnoleary/rave-source-localization), for Apple silicon and Intel/AMD
computers.

The localization code is the same as in [`../localization`](../localization): the build copies `ICA_Pipeline.R` and
`mne_seeg_pipeline_volume.py` from there.

## Run it

1. Install [Docker Desktop](https://www.docker.com/products/docker-desktop/) and open it.

2. In R on your computer, look up your RAVE folders:

   ```r
   raveio::raveio_getopt("data_dir")
   raveio::raveio_getopt("raw_data_dir")
   ```

3. In a terminal, start the image with those two folders in place of `YOUR_DATA_DIR` and `YOUR_RAW_DIR` (keep the quotes):

   ```sh
   docker run --rm -ti -p 127.0.0.1:3838:3838 \
     -v "YOUR_DATA_DIR":/data/rave_data/data_dir \
     -v "YOUR_RAW_DIR":/data/rave_data/raw_dir \
     seanmnoleary/rave-source-localization
   ```

   For example, if your folders are `/Users/yourname/rave_data/data_dir` and `/Users/yourname/rave_data/raw_dir`:

   ```sh
   docker run --rm -ti -p 127.0.0.1:3838:3838 \
     -v "/Users/yourname/rave_data/data_dir":/data/rave_data/data_dir \
     -v "/Users/yourname/rave_data/raw_dir":/data/rave_data/raw_dir \
     seanmnoleary/rave-source-localization
   ```

4. Open <http://127.0.0.1:3838>, choose **ICA Source Localization**, load a subject, select the seizures and press
   **Run source localization**.

Press Ctrl+C in the terminal to stop. `127.0.0.1` keeps the page reachable from your own computer only; the dashboard has no
password, so do not open the port to a network.

On Linux, add `--user "$(id -u):$(id -g)"` so that the result files belong to you.

## What each subject needs

- Voltage imported and notch-filtered in RAVE with the wavelet step run (RAVE does not load a subject without it), an epoch file with one entry per seizure onset, and a saved reference. With the default settings the
  recording must run from 12 s before to 12 s after each onset.
- Electrode coordinates (`electrodes.csv`) and at least 8 electrodes.
- The FreeSurfer reconstruction in `raw_dir/<subject>/rave-imaging/fs`, including `mri/T1.mgz`.
- The head-model surfaces `inner_skull.surf`, `outer_skull.surf` and `outer_skin.surf` in its `bem` folder. FreeSurfer is not in the
  image, so make them beforehand on a computer that has it, with [`build_bem_surfaces.sh`](../localization/build_bem_surfaces.sh).

Without these three surfaces the default OpenMEEG head model cannot be built, and the module reports the seizure as an error. The
infinite-medium forward model, which can be chosen in the module, runs without them but is a simpler model.

## Results

Results are written to `YOUR_DATA_DIR/<project>/<subject>/rave/source_localization/`, unless another output folder is entered in the
module. Running a subject again replaces its earlier results in that folder. A run that localizes no seizure leaves them as they were. Folders typed into the module are paths inside the
container, so an output folder outside the two mounted ones needs its own `-v`.

Settings entered in the module are lost when the container stops; the result files stay.

Give Docker at least 8 GB of memory (Docker Desktop: Settings, Resources).

## Build it yourself

From the top folder of the repository:

```sh
docker build -t seanmnoleary/rave-source-localization -f rave_module/Dockerfile .
```

| File | Contents |
|---|---|
| `Dockerfile` | The image: R 4.6.1, CRAN packages as of 2026-10-01, RAVE packages at fixed commits, Python 3.14 |
| `install_r_packages.R`, `requirements.txt` | R and Python packages with their versions |
| `configure_rave.R` | RAVE folders inside the container |
| `app/` | The dashboard that hosts the module |
| `ica_sloreta_explorer/` | The module |
