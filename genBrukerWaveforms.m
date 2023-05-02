function genBrukerWaveforms(freqs, branks, bvals, dirs, gradID,refgrad,Gmax,tsep)
% 
% e.g., for a typical OGSE scan with several frequencies
%   freqs   = [0,               30,              60];
%   branks  = [1,               1,               1];
%   bvals   = {[0, 1000, 2500], [0, 1000, 2500], [0, 1000, 2500]};
%   dirs    = {[3, 10,    10],  [3, 10,    10],  [3, 10,    10]};   

% TODO:
% I need to account for gnet with brank > 1 to allow for rotating
% STE waveforms? Maybe it's fine if I use a lower Gmax (say 700 for insert)
% and assume the channels can be on at the same time.

% Set parameters based on gradient parameters
switch gradID
    case '9insert'
        % Bruker 9.4 T with gradient insert
        risetime = 150*1.05; % us
        params.Gmax = 700; % mT/m. Don't go right to max because of gradient duty cycle issues
        params.Smax = params_OGSE.Gmax/risetime*1000; % mT/m/ms
        params.tsep = 7.5; % ms
    otherwise
        error('Unknown scannerID')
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
for n = 1:freqs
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
    if any(brank > 1)
        if dirFact > 1
            warning('On paravision 360 pulse sequence, can not mix brank>1 with efficient dir schemes')
            dirFact = 1;
        end
    end
%     % Determine which frequency case we're dealing with
%     if (freqs(n) > 0)
%         if min(freqsNon0) == freqs(n)
%             % Lowest non-zero freq
%             params.freqSearchMode = 0;
%         else
%             params.freqSearchMode = 1;
%         end
%     end
    out = genDiffGradWaveforms([],mb,brank(n),freqs(n),dirFact,params);
    gtimeAll(n) = length(out.Ghalves{1})*out.params.dt;
end

% outputs
if hadEffDir
    warning('Be sure to enable efficient dir schemes in pulse sequence GUI to get expected b-values');
end

end