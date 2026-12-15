% Example: generate the waveforms and direction table for a protocol with
% STE, LTE PGSE and LTE OGSE (frequency tuned bipolar, 60 Hz), for the
% dtiEpiFreeShapes sequence.
%
% Output files are written to the "output" folder (created if missing),
% prefixed with "filename".

%% dMRI protocol (one column per shape)
% freqs: OGSE frequency (Hz). Positive = frequency tuned bipolar,
%        negative = standard OGSE, 0 = PGSE.
protocol.freqs   = [0,        0,               60];
protocol.branks  = [3,        1,               1];               % 1 = LTE, 3 = STE
protocol.bvals   = {[2000],   [0, 1000, 2000], [0, 1000, 2000]}; % s/mm^2
protocol.dirs    = {[30],     [6, 40,   40],   [6, 40,   40]};   % directions per b-value

%% Scanner hardware
% Use a lab preset (see scannerPresets) ...
hardware = '9insert';
% ... or define your own:
% hardware = struct('Gmax', 950, 'risetime', 150*1.05, 'tsep', 7);  % mT/m, us, ms

%% Options
optIn.EulAng = 0;   % 0: directions as vectors. 1: Euler angles (rotations, e.g., for STE)
% Direction sets for counts other than 1, 2, 3, 4, 6, 9, 10 are optimized.
% STE with Euler angles always uses the GFO toolbox
% (https://github.com/Neurophysics-CFIN/GFO), which must then be on the
% path. Defaults shown; see help genDir.
% optIn.dirOpt.costS2     = 'builtin'; % LTE directions. 'ESRS2' to use GFO
% optIn.dirOpt.costSO3    = 'GFOD2';   % STE with Euler angles
% optIn.dirOpt.useLibrary = 0;         % 1: use GFO precomputed sets when available

%% Run
outDir = 'output';
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
filename = fullfile(outDir, 'example');   % prefix for all output files
[waveforms, volumes] = genBrukerWaveforms(filename, protocol, hardware, optIn);

%% Other protocols to try (replace the protocol above)
% Efficient direction scheme (LTE only, 4/6/10 directions): several axes play
% at full amplitude at once, so the net gradient exceeds Gmax (sqrt(2)*Gmax
% for 6 or 10 directions, sqrt(3)*Gmax for 4) and gradient times are shorter. Enable efficient direction schemes in the
% sequence GUI. Not available when the protocol includes STE.
%   protocol.freqs   = [0,               57,              -119];
%   protocol.branks  = [1,               1,               1];
%   protocol.bvals   = {[0, 1000, 2450], [0, 1000, 2450], [1000, 2450]};
%   protocol.dirs    = {[4, 10,   10],   [4, 10,   10],   [10,   10]};
%
% Similar protocol with 40 directions (not efficient). freqSearchAll = 1
% adds OGSE periods instead of lowering the frequency to reach the b-value.
%   protocol.freqSearchAll = [0 1 1];
%   protocol.freqs   = [0,               -58,             -119];
%   protocol.branks  = [1,               1,               1];
%   protocol.bvals   = {[0, 1000, 2450], [1000, 2450],    [1000, 2450]};
%   protocol.dirs    = {[6, 40,   40],   [40,   40],      [40,   40]};
