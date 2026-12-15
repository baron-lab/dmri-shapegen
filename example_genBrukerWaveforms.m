% Example: generate the waveforms and direction table for a DoD
% (diffusion-weighted OGSE) protocol for the dtiEpiFreeShapes sequence.
%
% Output files are written to the "output" folder (created if missing),
% prefixed with "filename".

%% dMRI protocol (one column per shape)
% freqs: OGSE frequency (Hz). Positive = frequency tuned bipolar,
%        negative = standard OGSE, 0 = PGSE.
protocol.freqs   = [0,               57,              -119];
protocol.branks  = [1,               1,               1];      % 1 = LTE, 3 = STE
protocol.bvals   = {[0, 1000, 2450], [0, 1000, 2450], [1000, 2450]};   % s/mm^2
protocol.dirs    = {[4, 10,   10],   [4, 10,   10],   [10,   10]};     % directions per b-value

%% Scanner hardware
% Use a lab preset (see scannerPresets) ...
hardware = '9insert';
% ... or define your own:
% hardware = struct('Gmax', 950, 'risetime', 150*1.05, 'tsep', 7);  % mT/m, us, ms

%% Options
optIn.EulAng = 0;   % 0: directions as vectors. 1: Euler angles (rotations, e.g., for STE)

%% Run
outDir = 'output';
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
filename = fullfile(outDir, 'DoD');   % prefix for all output files
[waveforms, shapeNumber] = genBrukerWaveforms(filename, protocol, hardware, optIn);

%% Other protocols to try (replace the protocol above)
% Might be appropriate for ex vivo
%   protocol.freqs   = [0,               35,              66];
%   protocol.branks  = [1,               1,               1];
%   protocol.bvals   = {[0, 2250, 4500], [2250, 4500],    [2250, 4500]};
%   protocol.dirs    = {[10, 10,   10],  [10,   10],      [10,   10]};
%
% Efficient direction scheme vs DoD sequence (40 directions needs GFO on the path)
%   protocol.freqSearchAll = [0 1 1];
%   protocol.freqs   = [0,               -58,             -119];
%   protocol.branks  = [1,               1,               1];
%   protocol.bvals   = {[0, 1000, 2450], [1000, 2450],    [1000, 2450]};
%   protocol.dirs    = {[6, 40,   40],   [40,   40],      [40,   40]};
%
% STE + LTE (30 and 40 directions need GFO on the path)
%   protocol.freqs   = [0,               0];
%   protocol.branks  = [3,               1];
%   protocol.bvals   = {[4500],          [0, 2250, 4500]};
%   protocol.dirs    = {[30],            [6, 40,   40]};
