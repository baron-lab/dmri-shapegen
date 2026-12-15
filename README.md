# dmri-shapegen

MATLAB tools to generate diffusion gradient waveforms and the matching gradient
direction table for a full diffusion MRI protocol on Bruker scanners.

It supports linear tensor encoding (including oscillating gradient spin echo,
OGSE) and spherical tensor encoding.

dmri-shapegen builds a scanner-ready protocol with:
- Bruker gradient waveform files and the gradient direction table, ready for the sequence.
- One common gradient time for all shapes (waveforms) of the protocol.
- b-value scaling per shell.
- Volume ordering that spreads the gradient duty cycle over the scan.
- Oscillating gradients: frequency-tuned bipolar (FTB) and standard OGSE.
- Spherical tensor encoding (STE), rotated per volume, including spectrally
  isotropic STE (STE_SI).

It is meant to be used with the **dtiEpiFreeShapes** pulse sequence
(<https://github.com/baron-lab/dtiEpiFreeShapes>). The sequence repository is
private because of Bruker license restrictions; to request access, contact
Dr. Corey Baron (<corey.baron@uwo.ca>).

## Requirements

- MATLAB (tested on R2024b) with the Optimization Toolbox.
- Signal Processing Toolbox, only for STE with frequency > 0 (STE_SI).
- Optional: the [GFO toolbox](https://github.com/Neurophysics-CFIN/GFO), only
  in the cases listed in [Direction tables](#direction-tables). Add its root
  folder to the path (`addpath`); see its README for its own requirements.

## Quick start

```matlab
addpath('/path/to/dmri-shapegen')
example_genBrukerWaveforms   % writes the files to ./output
```

[`example_genBrukerWaveforms.m`](example_genBrukerWaveforms.m) runs a protocol
with three shapes (STE, LTE PGSE, LTE FTB at 60 Hz) and includes other
protocols to try, among them an efficient direction scheme. The main call is:

```matlab
[waveforms, volumes] = genBrukerWaveforms(filename, protocol, hardware, optIn);
```

## Defining a protocol

A protocol is a set of **shapes**. Each shape is one waveform, used for one or
more b-values. Fields have one entry per shape:

| Field    | Meaning |
|----------|---------|
| `freqs`  | Frequency (Hz). `0`: PGSE. LTE: positive = frequency-tuned bipolar, negative = standard OGSE. STE: any non-zero value gives STE_SI (sign ignored). |
| `branks` | b-tensor rank. `1`: linear (LTE). `3`: spherical (STE). |
| `bvals`  | Cell array: b-values of the shape (s/mm²). |
| `dirs`   | Cell array: number of directions for each b-value. |

```matlab
protocol.freqs  = [0,        0,               60];
protocol.branks = [3,        1,               1];
protocol.bvals  = {[2000],   [0, 1000, 2000], [0, 1000, 2000]};
protocol.dirs   = {[30],     [6, 40,   40],   [6, 40,   40]};
```

Planar tensor encoding (PTE, `branks = 2`) is not supported yet. Optional fields
(`OGSEtypes`, `freqSearchAll`) are described in `help genBrukerWaveforms`.

## Defining the scanner hardware

Use a preset for the scanners in our lab (`'9insert'`, `'xmr'`, `'15insert'`;
see `help scannerPresets`), or define your own:

```matlab
hardware.Gmax     = 950;   % max gradient amplitude to use (mT/m)
hardware.risetime = 160;   % time from 0 to Gmax (us). Or give hardware.Smax (mT/m/ms)
hardware.tsep     = 7;     % time between the two diffusion waveforms, around the 180 (ms)
```

Choose `Gmax` below the hardware maximum to stay clear of duty cycle limits.
The slew rate is computed as `Gmax/risetime`, so with `risetime` the ramp
duration does not depend on `Gmax`; with `Smax` it does.

## Options

`optIn` is optional:

| Field       | Meaning |
|-------------|---------|
| `EulAng`    | `0` (default): direction table as vectors. `1`: as Euler angles (for PTE/STE). |
| `staticSTE` | `1`: STE is not rotated (identity rows in the table), and each channel can reach `Gmax`. Default `0`. |
| `steTypef0` | STE design for frequency 0. See `help genDiffGradWaveforms`. |
| `dirOpt`    | Direction set options. See [Direction tables](#direction-tables) and `help genDir`. |

## Direction tables

- **1, 2, 3, 4, 6, 9, 10 directions:** built-in tables. 4 and 10 are efficient
  schemes. Use with caution.
- **Other counts (LTE, or STE without Euler angles):** a spiral starting set
  refined by electrostatic repulsion (built in). Set
  `optIn.dirOpt.costS2 = 'ESRS2'` to use GFO instead.
- **STE with Euler angles (`EulAng = 1`):** rotations
  optimized on SO(3) with GFO (`'GFOD2'` by default, `optIn.dirOpt.costSO3`).
  GFO must be on the path.

For optimized direction sets, every second vector is negated so the set covers
the whole sphere.

## STE capabilities

- **Frequency 0:** several STE designs, selected with `optIn.steTypef0`
  (see `help genDiffGradWaveforms`).
- **STE_SI (frequency > 0):** spherical tensor encoding whose three gradient
  axes are built from the same OGSE waveform, so all axes share the same
  frequency centroid, with an isotropic b-tensor and equal b-value per axis.
  Select it with a non-zero `freqs` for an STE shape (the sign is ignored).
  Be aware that:
  - STE_SI needs long waveforms and can set the gradient time of the whole
    protocol (e.g., 21 ms for b = 2000 s/mm² at 60 Hz on `'9insert'`), which
    also stretches the other shapes.
  - Small cross-terms can remain in the b-tensor (up to ~3% of its trace in
    our tests); check `waveforms{n}.bmat`.
  - It can produce large concomitant field terms (a warning is printed).

## Output

Files, for `filename = 'output/example'` in the example:

```
output/
├── example_shape1_8320us_rank3_freq54     # waveform of shape 1 (Bruker gradient waveform file)
├── example_shape2_8320us_rank1_freq18
├── example_shape3_8320us_rank1_freq64
├── example_dirTab_8320us_202dir.dat       # gradient direction table (202 volumes)
└── example_volumes_8320us.mat             # volumes: per-volume information (see below)
```

- **Waveform files** `<filename>_shape<n>_<gradient time>us_rank<brank>_freq<f>`:
  normalized waveform (x, y, z) for each side of the 180 pulse. `f` is the
  measured frequency centroid (Hz), averaged over the axes for STE.
- **Direction table** `<filename>_dirTab_<gradient time>us_<volumes>dir.dat`:
  one line per volume, `Vector[i] = ( c1, c2, c3, scale, shape )`. `c1 c2 c3` is
  the direction vector, or the Euler angles with `EulAng = 1`; `scale` sets the
  b-value of the volume; `shape` is the waveform file to play.

Returned values:

- `waveforms`: one struct per shape, with the waveform (`GAll`, `Ghalves`,
  mT/m), the b-matrix (`bmat`, s/mm²), the frequency centroid
  (`freqCentroid`) and spectrum, `brank`, `freq` (Hz, mean centroid), and the
  parameters used.
- `volumes`: one entry per volume, in the order of the direction table:
  `shapeIndex`, `bval` (s/mm²), `brank`, `freq` (Hz, mean centroid) and `dir`
  (direction vector, or Euler angles with `EulAng = 1`). Also saved as
  `<filename>_volumes_<gradient time>us.mat`.

The console reports the gradient time and the maximum gradient amplitude
used. A figure shows the volume ordering for quality assurance.

## Citation

*To be added.*

## License

MIT. See [LICENSE](LICENSE).

## Contact

Dr. Corey Baron (<corey.baron@uwo.ca>).
