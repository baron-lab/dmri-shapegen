function [waveforms, volumes] = genBrukerWaveforms(filename, protocol, hardware, optIn)
%
% Outputs:
% waveforms: cell array, one struct per shape (see genDiffGradWaveforms),
%   plus fields brank and freq (Hz; mean frequency centroid over the axes).
% volumes: struct, one entry per volume, in the order of the direction table:
%   shapeIndex : shape (waveform) played by the volume
%   bval       : nominal b-value (s/mm^2)
%   brank      : b-tensor rank (1 = LTE, 3 = STE)
%   freq       : frequency of the shape (Hz; mean frequency centroid)
%   dir        : direction vector, or Euler angles with optIn.EulAng = 1
%   Also saved to <filename>_volumes_<gradient time>us.mat
%
% protocol: struct describing the dMRI protocol, one entry per shape:
%   freqs   : OGSE frequency per shape (Hz). Use a pos value for freq tuned
%             bipolar and a neg value for standard OGSE. For STE, any
%             non-zero value gives spectrally isotropic STE (STE_SI, sign
%             ignored), which can lengthen the gradient time of all shapes.
%   branks  : b-tensor rank per shape (1 = LTE, 3 = STE)
%   bvals   : cell array, b-values per shape (s/mm^2)
%   dirs    : cell array, number of directions per b-value
%   Optional:
%   OGSEtypes     : per shape. 0: standard. 1: frequency tuned bipolar.
%                   2: OGSE with 0 Hz component. Overrides the sign of freqs.
%   freqSearchAll : per shape. If the b-value is not achievable: 0 reduce
%                   frequency (default), 1 add periods.
%
% e.g., for a typical OGSE scan with several frequencies
%   protocol.freqs   = [0,               30,              60];
%   protocol.branks  = [1,               1,               1];
%   protocol.bvals   = {[0, 1000, 2500], [0, 1000, 2500], [0, 1000, 2500]};
%   protocol.dirs    = {[3, 10,    10],  [3, 10,    10],  [3, 10,    10]};
%
% hardware: preset name (see scannerPresets) or a struct with fields
%   Gmax [mT/m], risetime [us] (or Smax [mT/m/ms]), tsep [ms].
%
% optIn: optional struct. Fields include
%   EulAng    : 1 to write the direction table as Euler angles (rotations),
%               0 for direction vectors (default)
%   staticSTE : 1 to not rotate STE waveforms: STE rows of the direction table
%               are the identity, and each gradient channel is scaled to Gmax
%               independently. 0 (default): STE is rotated and scaled so the
%               net gradient stays below Gmax for any rotation.
%   steTypef0 : STE design for freq = 0 (see genDiffGradWaveforms)
%   dirOpt    : direction set optimization options (see genDir)
%
% See example_genBrukerWaveforms.m for a full example.

if nargin<3
    error('insufficient number of input arguments')
end

% Unpack protocol
freqs  = protocol.freqs;
branks = protocol.branks;
bvals  = protocol.bvals;
dirs   = protocol.dirs;

% Set default parameters
params.staticSTE = 0; % 1: STE waveforms are not rotated (identity rows in the direction table),
                      % so each channel can be scaled to Gmax independently.
params.brank3Scale = 'net'; % The paravision pulse sequence rotates STE (brank=3) encodings, so we need
                            % to account for that here.

% Set parameters based on gradient hardware
hw = checkHardware(hardware);
params.Gmax = hw.Gmax; % mT/m
params.Smax = hw.Smax; % mT/m/ms
params.tsep = hw.tsep; % ms

% Check extra inputs. 
if ~exist("optIn","var")
    optIn = [];
end
if isfield(optIn,"staticSTE") && ~isempty(optIn.staticSTE)
    params.staticSTE = optIn.staticSTE;
    if params.staticSTE
        params.brank3Scale = 'single';
    end
end
if isfield(protocol,"OGSEtypes") && ~isempty(protocol.OGSEtypes)
    % 0: standard. 1: frequency tuned bipolar (default). 2: OGSE with 0 Hz component
    % same size as "freqs" input
    OGSEtypes = protocol.OGSEtypes;
else
    OGSEtypes = (freqs >= 0);
end
if isfield(optIn,"steTypef0") && ~isempty(optIn.steTypef0)
    if (optIn.steTypef0==1) && (~params.staticSTE)
        warning('steTypef0==1 NOT recommended, since the paravision pulse sequence now rotates STE waveforms');
    end
    params.steTypef0 = optIn.steTypef0;
end
if isfield(optIn,"EulAng") && ~isempty(optIn.EulAng)
    % 1: direction table as Euler angles (rotations). 0: direction vectors (default)
    EulAng = optIn.EulAng;
else
    EulAng = 0;
end
if isfield(optIn,"dirOpt")
    % GFO options for direction counts without a built-in table (see genDir)
    dirOpt = optIn.dirOpt;
else
    dirOpt = [];
end
if isfield(protocol,"freqSearchAll") && ~isempty(protocol.freqSearchAll)
    freqSearchAll = protocol.freqSearchAll;
else
    freqSearchAll = zeros(size(freqs));
end

if isempty(filename)
    filename = 'test';
end

% GFO is only needed for STE with Euler angles (more than 1 direction), or
% if dirOpt.costS2 is a GFO mode and a direction count has no built-in table
builtinDirs = [1 2 3 4 6 9 10];
gfoS2 = isfield(dirOpt,"costS2") && ~isempty(dirOpt.costS2) && ~strcmp(dirOpt.costS2, 'builtin');
for n = 1:length(dirs)
    steRot = (EulAng == 1) && branks(n) > 1.5 && ~params.staticSTE;
    needGFO = (steRot && any(dirs{n} > 1)) || ...
              (~steRot && gfoS2 && any(~ismember(dirs{n}, builtinDirs)));
    if needGFO && exist('GFO_generateSet', 'file') ~= 2
        error(['Shape %d needs the GFO toolbox on the path (STE with Euler angles, or a GFO\n' ...
               'dirOpt.costS2 with direction counts other than %s).\n' ...
               'Get it from https://github.com/Neurophysics-CFIN/GFO and addpath its root folder.'], ...
               n, mat2str(builtinDirs))
    end
end

% Set ogse types
freqs = abs(freqs); 

% Find dirfact
fprintf('WARNING: TODO: make pulse sequence able to handle efficient schemes for OGSE while allowing\n  non-efficient for PGSE; then make this code only check max b shell,\n  and then later look for middle b-shells getting scaled too high\n')
fprintf('  For now ALL b-values must have directions be 4, 6, or 10 to have efficient schemes work\n')
dirFact = sqrt(3);
ND = 0;
for n = 1:length(freqs)
    ND = ND + sum(dirs{n});
    % Account for efficient direction schemes
    for ind=1:length(dirs{n})
        if bvals{n}(ind) > 5
            if (dirs{n}(ind) == 10) || (dirs{n}(ind) == 6)
                dirFact = min(dirFact,sqrt(2));
            elseif dirs{n}(ind) == 4
                dirFact = min(dirFact,sqrt(3));
            else
                dirFact = 1;
            end
        end
        if any(branks > 1)
            if dirFact > 1
                %warning('On paravision 360 pulse sequence, can not mix brank>1 with efficient dir schemes')
                dirFact = 1;
            end
        end
    end
end

% Find TE limiting case. 
% For the smallest non-zero frequency, force to use
% a single period. For others, fill in extra time with extra periods when
% possible, and then adjust freq to get desired b-values from there
freqsNon0 = freqs(freqs>0);
gtimeAll = zeros(length(freqs),1);
for n = 1:length(freqs)
    if OGSEtypes(n) < 2
        % Account for efficient direction schemes
        mb = max(bvals{n});
        % Determine which frequency case we're dealing with
        if (freqs(n) > 0)
            % if min(freqsNon0) == freqs(n)
            %     % Lowest non-zero freq
            %     params.freqSearchMode = 0;
            % else
            %     % Skip higher frequencies, since design strategy is to not 
            %     % limit TE based on them.
            %     continue;
            % end
            params.freqSearchMode = freqSearchAll(n);
        end
        params.OGSEtype = OGSEtypes(n);
        out = genDiffGradWaveforms([],mb,branks(n),freqs(n),dirFact,params);
        gtimeAll(n) = length(out.Ghalves{1})*out.params.dt;
    end
end


% Build all waveforms using longest TE
[gtime, gtimeInd] = max(gtimeAll);
fprintf('Limiting case for gradient time: freq = %.1f, brank = %d\n', freqs(gtimeInd), branks(gtimeInd))
gtime = gtime + 2*out.params.dt; % Avoid off by 1 errors
dirOut = [];
dutyScl = [];
waveforms = cell(length(freqs),1);
gMaxAll = zeros(length(freqs),1);
for n=1:length(freqs)
    % Compute waveforms
    mb = max(bvals{n});
    params.OGSEtype = OGSEtypes(n);
    params.freqSearchMode = freqSearchAll(n);
    waveforms{n} = genDiffGradWaveforms(gtime,mb,branks(n),freqs(n),dirFact,params);
    waveforms{n}.brank = branks(n);
    waveforms{n}.freq = mean(waveforms{n}.freqCentroid); % measured, also for PGSE and STE at freqs = 0
    gMaxAll(n) = max(sqrt(sum(waveforms{n}.GAll.^2,2)));
    % Save waveform to file
    fname_a = sprintf('%s_shape%d_%dus_rank%d_freq%d', filename, n, round(gtime*1000), branks(n), round(waveforms{n}.freq));
    if isempty(waveforms{n}.Ghalves{2})
        saveBrukerWaveform(fname_a,waveforms{n}.Ghalves{1},waveforms{n}.params.dt/1000,params.tsep/1000);
    else
        saveBrukerWaveform(fname_a,waveforms{n}.Ghalves,waveforms{n}.params.dt/1000,params.tsep/1000);
    end
end
shapeScale = gMaxAll/max(gMaxAll); % Extra scaling needed per shape

% Compute directions and scalings
for n=1:length(freqs)
    mb = max(bvals{n});
    % Compute direction table
    for nd = 1:length(dirs{n})
        % EulAng specifies whether optimization/output is in terms of dirvec or euler angles
        if params.staticSTE && branks(n) > 1.5
            % Non-rotated STE: identity rotation for every row of this shape
            if EulAng == 1
                dirOut_a = zeros(dirs{n}(nd),3);           % Euler angles [0 0 0]
            else
                dirOut_a = repmat([1 0 0],dirs{n}(nd),1);  % waveform x-axis stays on x
            end
        elseif EulAng == 1
            if branks(n) > 1.5 
                dirOut_a = genDir(dirs{n}(nd),1,1,dirOpt);
            else
                dirOut_a = genDir(dirs{n}(nd),1,0,dirOpt);
            end
        else
                dirOut_a = genDir(dirs{n}(nd),0,0,dirOpt);
        end
        dirScale_a = repmat(sqrt(bvals{n}(nd)/mb), dirs{n}(nd), 1);
        dirScale_b = shapeScale(n)*dirScale_a; % this is scaling the psd does, because the waveforms are normalized
        % Columns: dir (3), scale, shape | per-volume info (not written to the
        % table): b-value, b-tensor rank, frequency
        dirOut = cat(1,dirOut,[dirOut_a, dirScale_b, repmat(n,dirs{n}(nd),1), ...
            repmat([bvals{n}(nd), branks(n), waveforms{n}.freq], dirs{n}(nd), 1)]);
        % Compute gradient duty cycle factor
        dutyScl = cat(1,dutyScl,sum(abs(waveforms{n}.GAll(:)))*dirScale_a);
    end
    % Check for scaling issues
    if EulAng == 0
        dirmax = max(max(abs(dirOut(:,1:3))));
        if abs(1/dirmax - dirFact) > 0.05
            error('dirFact mismatch. Possible that innefficient dir scheme used for a b-shell close to the max b')
        end
    end

    % Report values to user
    if branks(n) < 3
        fprintf('Shape %d: bmax = %f, freq centroid = %.1f, brank = %f\n', n, trace(waveforms{n}.bmat),...
        waveforms{n}.freqCentroid, rank(waveforms{n}.bmat,trace(waveforms{n}.bmat)/6))
    else
        fprintf('Shape %d: bmax = %f, freq centroid = [%.1f, %.1f, %.1f], brank = %f\n', n, trace(waveforms{n}.bmat),...
        waveforms{n}.freqCentroid, rank(waveforms{n}.bmat,trace(waveforms{n}.bmat)/6))
    end
end
% Error checking
if any(dirOut(:,4)>1)
    error('Gradient scaling > 1 detected')
end

% Reorder directions to distribute gradient duty cycle
dirOut = sortDirs(dirOut,dutyScl);

% Figure to show interleaving for QA
volIdx = 1:size(dirOut,1); DutyCycle   = dirOut(:,4); DiffShapes  = dirOut(:,5);

figure
hold on
% One scatter series per shape (plain scatter: no extra toolbox needed)
shapeIDs = unique(DiffShapes);
colors = 'rgbcm'; markers = 'o^sdp';
h = gobjects(numel(shapeIDs),1);
for k = 1:numel(shapeIDs)
    idx = DiffShapes == shapeIDs(k);
    h(k) = scatter(volIdx(idx), DutyCycle(idx), 64, colors(mod(k-1,5)+1), markers(mod(k-1,5)+1), 'filled');
end
legendLabels = arrayfun(@(x) sprintf('Shape %d', x), shapeIDs, 'UniformOutput', false);

legend(h, legendLabels, 'Location','bestoutside');
xlabel('Volume index'); ylabel('Duty cycle (b-value)');
title('Diffusion acquisition scheme'); grid on;

% Per-volume information, in the order of the direction table
volumes.shapeIndex = dirOut(:,5);
volumes.bval       = dirOut(:,6);
volumes.brank      = dirOut(:,7);
volumes.freq       = dirOut(:,8);
volumes.dir        = dirOut(:,1:3);
save(sprintf('%s_volumes_%dus.mat',filename,round(gtime*1000)),'volumes');

% Save directions file
if length(filename)>3 && strcmp(filename(end-3:end), '.dat')
    filename = filename(1:end-4);
end
% Start with info
filename = sprintf('%s_dirTab_%dus_%ddir', filename, round(gtime*1000), size(dirOut,1));
filename = [filename, '.dat'];
fid = fopen( filename, 'w' );
fprintf(fid, '[directions=%d]\n', size(dirOut,1));
fprintf(fid, 'CoordinateSystem = xyz\n');
fprintf(fid, 'Normalisation = unity\n');
for n=1:size(dirOut,1)
    fprintf( fid, 'Vector[%d] = ( %.5f, %.5f, %.5f, %.5f, %d )\n', n, dirOut(n,1), dirOut(n,2), dirOut(n,3), dirOut(n,4), round(dirOut(n,5)) );
end
fclose(fid);

% TODO: provide option to also save for camino sims?

% Outputs
if dirFact > 1
    warning('Be sure to enable efficient dir schemes in pulse sequence GUI to get expected b-values');
end
fprintf('gradient time is %.2f ms.\n', gtime)
fprintf('params.Gmax = %f; actual Gmax = %f\n', params.Gmax, max(gMaxAll))
end

function hw = checkHardware(hardware)
% Resolve the hardware input (preset name or struct) and validate it.
if ischar(hardware) || isstring(hardware)
    hw = scannerPresets(char(hardware));
elseif isstruct(hardware)
    hw = hardware;
else
    error('hardware must be a preset name (see scannerPresets) or a struct')
end
for f = {'Gmax', 'tsep'}
    if ~isfield(hw, f{1}) || isempty(hw.(f{1}))
        error('hardware struct is missing field "%s"', f{1})
    end
end
hasRise = isfield(hw, 'risetime') && ~isempty(hw.risetime);
hasSmax = isfield(hw, 'Smax') && ~isempty(hw.Smax);
if hasRise && hasSmax
    error('hardware struct: give either risetime [us] or Smax [mT/m/ms], not both')
elseif hasRise
    hw.Smax = hw.Gmax/hw.risetime*1000; % mT/m/ms
elseif ~hasSmax
    error('hardware struct is missing field "risetime" [us] (or "Smax" [mT/m/ms])')
end
if any([hw.Gmax, hw.Smax, hw.tsep] <= 0)
    error('hardware Gmax, risetime/Smax and tsep must be positive')
end
end
