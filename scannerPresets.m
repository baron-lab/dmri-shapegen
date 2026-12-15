function hw = scannerPresets(gradID)
% hw = scannerPresets(gradID)
%
% Returns the gradient hardware struct for the scanners available in the
% Baron lab. Use it as the hardware input of genBrukerWaveforms.
%
% Available presets:
%   '9insert'  : Bruker 9.4 T with gradient insert
%   'xmr'      : Bruker xmr gradient
%   '15insert' : Bruker 15.2 T with gradient insert
%
% For any other scanner, build the struct yourself with these fields:
%   hw.Gmax     : max gradient amplitude to use (mT/m). Use a value below
%                 the hardware maximum to stay clear of duty cycle limits.
%   hw.risetime : time to ramp from 0 to Gmax (us). Alternatively, give
%                 hw.Smax (max slew rate, mT/m/ms) instead of risetime.
%   hw.tsep     : time between the two diffusion gradient waveforms, i.e.,
%                 around the 180 pulse (ms).
%
% e.g.,
%   hw = struct('Gmax', 300, 'risetime', 200, 'tsep', 7);

switch gradID
    case '9insert'
        % Bruker 9.4 T with gradient insert
        hw.Gmax     = 950;        % mT/m. Not hardware max, to avoid duty cycle issues
        hw.risetime = 150*1.05;   % us
        hw.tsep     = 7;          % ms
    case 'xmr'
        % Bruker xmr gradient
        hw.Gmax     = 375;        % mT/m. Hardware max is 450; kept lower to be conservative
        hw.risetime = 185*1.05;   % us
        hw.tsep     = 7;          % ms
    case '15insert'
        % Bruker 15.2 T with gradient insert
        hw.Gmax     = 1000;       % mT/m. Not hardware max, to be conservative
        hw.risetime = 150*1.05;   % us
        hw.tsep     = 7;          % ms
    otherwise
        error('scannerPresets:unknownID', ...
            ['Unknown gradID ''%s''. Available presets: ''9insert'', ''xmr'', ''15insert''.\n' ...
             'For another scanner, pass a hardware struct with fields Gmax, risetime (or Smax) and tsep.'], ...
            gradID)
end
hw.name = gradID;
end
