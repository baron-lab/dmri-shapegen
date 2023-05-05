function genBrukerWaveforms(freqs, branks, bvals, dirs, gradID,tsep,Gmax,refgrad)
% 
% e.g., for a typical OGSE scan with several frequencies
%   freqs   = [0,               30,              60];
%   branks  = [1,               1,               1];
%   bvals   = {[0, 1000, 2500], [0, 1000, 2500], [0, 1000, 2500]};
%   dirs    = {[3, 10,    10],  [3, 10,    10],  [3, 10,    10]};   

if nargin == 0
    % Code for testing
    if (0)
        freqs   = [0,               30,              60];
        branks  = [1,               1,               1];
        bvals   = {[0, 1000, 2500], [0, 1000, 2500], [0, 1000, 2500]};
        dirs    = {[3, 10,    10],  [3, 10,    10],  [3, 10,    10]}; 
    else
        freqs   = [0,               0];
        branks  = [3,               1];
        bvals   = {[0, 1000, 2000], [0, 1000, 2000]};
        dirs    = {[6, 30,    30],  [3, 30,    40]}; 
    end
    gradID = '9insert';
    genBrukerWaveforms(freqs, branks, bvals, dirs, gradID);
elseif nargin<5
    error('insufficient number of input arguments')
end

% Set parameters based on gradient parameters
switch gradID
    case '9insert'
        % Bruker 9.4 T with gradient insert
        risetime = 150*1.05; % us
        params.Gmax = 700; % mT/m. Don't go right to max because of gradient duty cycle issues
        params.Smax = 800/risetime*1000; % mT/m/ms. Not using actual hardware Gmax to be slightly conservative
        params.tsep = 7.5; % ms
    otherwise
        error('Unknown scannerID')
end

% Check extra inputs. Note: 
if nargin>7 && ~isempty(refgrad)
    %NOTE: refgrad NOT recommended, since the paravision pulse sequence now rotates STE waveforms
    params.refgrad = refgrad;
end
if nargin>6 && ~isempty(Gmax)
    params.Gmax = Gmax;
end
if nargin>5 && ~isempty(tsep)
    params.tsep = tsep;
end

% The paravision pulse sequence rotates STE (brank=3) encodings, so we need
% to account for that here.
params.brank3Scale = 'net'; 

% Find TE limiting case. 
% For the smallest non-zero frequency, force to use
% a single period. For others, fill in extra time with extra periods when
% possible, and then adjust freq to get desired b-values from there
freqsNon0 = freqs(freqs>0);
gtimeAll = zeros(length(freqs),1);
hadEffDir = 0;
dirFactAll = zeros(length(freqs));
for n = 1:length(freqs)
    % Account for efficient direction schemes
    [mb, ind] = max(bvals{n});
    dirFact = 1;
    if (dirs{n}(ind) == 10) || (dirs{n}(ind) == 6)
        dirFact = sqrt(2);
        hadEffDir = 1;
    elseif dirs{n}(ind) == 4
        dirFact = sqrt(3);
        hadEffDir = 1;
    end
    if any(branks > 1)
        if dirFact > 1
            warning('On paravision 360 pulse sequence, can not mix brank>1 with efficient dir schemes')
            dirFact = 1;
        end
    end
    dirFactAll(n) = dirFact;
    % Determine which frequency case we're dealing with
    if (freqs(n) > 0)
        if min(freqsNon0) == freqs(n)
            % Lowest non-zero freq
            params.freqSearchMode = 0;
        else
            % Skip higher frequencies, since design strategy is to not 
            % limit TE based on them.
            continue;
        end
    end
    out = genDiffGradWaveforms([],mb,branks(n),freqs(n),dirFact,params);
    gtimeAll(n) = length(out.Ghalves{1})*out.params.dt;
end

% Build all waveforms using longest TE
gtime = max(gtimeAll);
params.freqSearchMode = 1; % decrease freq instead of adding periods if b-value not achievable in gtime
dirOut = [];
for n=1:length(freqs)
    % Compute waveform
    mb = max(bvals{n});
    out = genDiffGradWaveforms(gtime,mb,branks(n),freqs(n),dirFactAll(n),params);
    % TODO: save to file
    % Compute direction table
    for nd = 1:length(dirs{n})
        dirOut_a = genDir(dirs{n}(nd)); % Normalized to 1
        dirScale_a = repmat(sqrt(bvals{n}(nd)/mb), dirs{n}(nd), 1);
        dirOut = cat(1,dirOut,[dirOut_a, dirScale_a, repmat(n,dirs{n}(nd),1)]);
    end
    % Check for scaling issues
    dirmax = max(max(abs(dirOut(:,1:3))));
    if abs(1/dirmax - dirFactAll(n)) > 0.05
        error('dirFact mismatch. Possible that innefficient dir scheme used for a b-shell close to the max b')
    end
    % Report values to user
    if freqs(n) == 0
        freqOut = 0;
    else
        freqOut = mean(out.freqCentroid);
    end
    fprintf('Shape 1: bmax = %f, freq = %.1f, brank = %f\n', trace(out.bmat),...
        freqOut, rank(out.bmat,trace(out.bmat)/6))
end

% TODO: reorder directions and save file

% TODO: provide option to also save for camino sims?

% Outputs
if hadEffDir
    warning('Be sure to enable efficient dir schemes in pulse sequence GUI to get expected b-values');
end
% fprintf('gradient time is %f ms.\n')
% fprintf('params.Gmax = %f; actual Gmax = %f')

end