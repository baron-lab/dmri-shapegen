function out = genDiffGradWaveforms(gtime,bval,brank,freq,dirFact,params)
% [out] = genDiffGradWaveforms(gtime,bval,brank,freq,dirFact,params)
%
%  out = struct with all outputs
%
%  Inputs:
%  gtime = time for diffusion gradients on one side of 180 pulse (ms).
%          Provide empty array to minimize. If too small to achieve desired
%          bval, will be lengthened (with a warning thrown).
%  bval = target b-value (s/mm^2) 
%  brank = target rank of b-tensor. e.g., use 3 for spherical tensor 
%           encoding (STE), or 1 for standard linear tensor encoding (LTE).
%           Must be 1 or 3 (2, planar tensor encoding, is not supported yet)
%  freq = OGSE frequency (Hz)
%  dirFact = scaling factor of net grad based on dir scheme. e.g., a 4
%             direction tetrahedral scheme has a factor of sqrt(3), and a 6
%             direction efficient scheme has a factor of sqrt(2).
%  params: struct with fields (leave empty to populate with defaults):
%   tsep = time between two diff grad waveforms, for 180 pulse (ms)
%   Gmax = max single channel grad (mT/m)
%   Smax = max net slew (T/m/s = mT/m/ms)
%   dt   = discretization time (ms)
%   OGSEtype = OGSE waveform type. 
%              0 = standard
%              1 = frequency-tuned bipolar (default)
%              2 = Normal OGSE with increased 0Hz component to minimize
%              gradient duration
%   steTypef0 = spherical tensor encoding method for freq = 0
%      0: rotated trapezoidal QMAS (currently implemented on 3T and 7T). 
%	      - no gradient moment cross terms, so channels can be permuted. May be useful for averaging out diffusion time anisotropy
%      1: more efficient scheme, inspired by https://onlinelibrary.wiley.com/doi/full/10.1002/nbm.4213
%         - has gradient moment cross terms between Gx and Gy, so gradient channels cannot be swapped (otherwise concomitant grad errors)
%      2: quite innefficient, but close to isotropic when considering diffusion frequency content
%   refGrad = [gradAmp [mT/m], gradFlatTopDur [ms], rampDur [ms]]. e.g., in bruker
%       diffWaveform sequence, look at RefSliceGrad, RefPul.Length,
%       riseTime on single parameter tab.
%       ONLY used for STE encoding
%   freqSearchMode: To achieve desired b-value for OGSE/FTB, when b-value is too low for single period, the algorithm will:
%       0: reduce frequency (default)
%       1: add periods
%   brank3Scale: how to scale gradients when brank = 3
%       'single': treat params.Gmax as the maximum for any single gradient
%                 (default)
%       'net'   : treat params.Gmax as the net gradient amplitude
%                 considering all channels together. Required if the
%                 waveform will be rotated. This is done automatically for
%                 PTE (i.e., brank=2).
%


  % Set any missing inputs
  if nargin < 6
    params = [];
  end
  params = setDefaults(params);
  out.fcnInput = {gtime,bval,brank,freq,dirFact};
  out.params = params;

  % Error checking
  if freq>0 && freq<10 
      warning('non-zero freq < 10 Hz. Very small requested frequency will lead to massive TE')
  end
  if (freq > 80) && (params.OGSEtype == 1)
      warning('Dual loop diffusion scheme not recommended for frequencies above 80 Hz')
  end
  if (dirFact > sqrt(3)) || (dirFact < 1)
      error('Maximum value of dirFact is sqrt(3). Min is 1.')
  end
  
  % Determine risetime [ms]. Multiply by sqrt(3) so that simultaneous
  % slewing does not cause net slew to exceed provided value.
  rtime = params.Gmax/params.Smax*sqrt(3);
  Nramp = ceil(rtime/params.dt);
  Nsep = round(params.tsep/params.dt);
  Nsep = Nsep + mod(Nsep,2); % Make it even for later assumption
  
  % Set gtime if not provided
  if isempty(gtime)
      gtime = 10*rtime;
      gtimeIn = 0;
  else
      gtimeIn = 1;
  end

  % Define constants
  %gam = 2*pi*42.576e6;
  dt = params.dt;

  % Find gradients for target b-value
  bvalOut = 0;
  Nextra = 0;
  Gscl = params.Gmax;
  gtimeMax = [];
  gtimeMaxSet = 100; 
  gtimeMin = gtime;
  nit = 0;
  tryAddExtraPeriods = 0;
  if gtimeIn
      tryAddExtraPeriods = 1;
  end
  while abs(bvalOut - bval) > 0.001
      % Generate waveform shape
      if brank < 1.5
          % Linear tensor encoding (LTE)
          if freq > 0
              for n=0:tryAddExtraPeriods
                  if params.OGSEtype == 0
                      [G, Ghalves] = genOGSE(Nramp, Nsep, freq, dt, Nextra);
                  elseif params.OGSEtype == 1
                      [G, Ghalves] = genFTB(Nramp, Nsep, freq, dt, Nextra);
                  else 
                      [G, Ghalves] = genFreqLTE(Nramp, Nsep, freq, dt, gtime);
                  end
                  if n==0 && tryAddExtraPeriods
                      % Fill up requested time with extra periods if we can
                      Nextra = max(floor((gtime - size(Ghalves{1},1)*dt)/1000*freq), 0);
                      tryAddExtraPeriods = 0;
                  end
              end
          else
              Ghalves{1} = [makeTrap(ceil(gtime/dt)-1,Nramp); 0];
              Ghalves{2} = [];
              G = [-Ghalves{1}; zeros(Nsep,1); Ghalves{1}];
          end
      elseif (brank > 1.5) && (brank<2.5)
          % Planar tensor encoding (PTE). Not implemented yet.
          % TODO: use something similar to qmastrap for f=0. Can use DODE for f>0
          error('Planar tensor encoding (PTE, brank = 2) is not supported yet. Use brank = 1 (LTE) or 3 (STE).')
          % Scale so that rotations do not cause gradient overshoots
          Gnet = sqrt(max(sum(G.^2,2)));
          G = G/Gnet;
      else
          % Spherical tensor encoding (STE)
          if (freq==0)
              switch params.steTypef0
                  case 0
                      [G, Ghalves] = genIsoF0_qmastrap(ceil(gtime/dt),Nsep,Nramp,params);
                  case 1
                      [G, Ghalves] = genIsoF0_cardiacInspired(ceil(gtime/dt),Nsep,Nramp,params);
                  case 2
                      [G, Ghalves] = genIsoF0_spectIso(ceil(gtime/dt),Nsep,Nramp);
              end
          else
              [~, basewf] = genOGSE(Nramp, Nsep, freq, dt, Nextra);
              [G, Ghalves] = genSTE_SpecIsotropic(basewf, Nsep, dt);
          end
          if strcmp(params.brank3Scale,'net')
              % Scale so that rotations do not cause gradient overshoots
              Gnet = sqrt(max(sum(G.^2,2)));
              G = G/Gnet;
          end
      end 
      
      % Make changes to try to get to target b-value
      bvalOut = sum(calcb(dirFact*Gscl*G,dt));
      if freq > 0
          if bvalOut < bval
              % Need extra periods
              if params.freqSearchMode == 1
                  Nextra = Nextra + 1;
                  fprintf('  INFO: Added OGSE/FTB period to reach desired b: total %d extra periods\n', Nextra)
              else
                  freq = freq-1;
                  fprintf('  INFO: Decreasing freq to achieve target b-value: new is %.1f Hz\n', freq)
                  if freq < 1
                      error('Requested b-value too large')
                  end
              end
          else
              % Can simply scale gradients down
              Gscl = sqrt(bval/bvalOut)*Gscl;
              bvalOut = bval;
          end
      else
          if abs(gtimeMax-gtimeMin)<=2*dt 
              break;
          end
          if bvalOut < bval
              % Need extra time
              if gtime == gtimeMax
                  gtime = 2*gtime;
              elseif isempty(gtimeMax)
                  gtime = gtimeMaxSet; 
                  gtimeMax = gtime;
              else
                  gtimeMin = gtime;
                  gtime = 0.5*(gtimeMin + gtimeMax);
              end
              gtimeIn = 0;
          else
              if gtimeIn || abs(bvalOut - bval)<10 || abs(bvalOut/bval)<1.01
                  % simply scale gradients down if ample gtime provided, or
                  % if we're close to converging
                  Gscl = sqrt(bval/bvalOut)*Gscl;
                  bvalOut = bval;
              else
                  % Try to minimize time
                  gtimeMax = gtime;
                  gtime = 0.5*(gtimeMin + gtimeMax);
              end
          end
      end
      nit = nit+1;
      if nit>1000
          error('Cannot converge to b-value')
      end
  end
  G = Gscl*G;
  Ghalves{1} = Gscl*Ghalves{1};
  Ghalves{2} = Gscl*Ghalves{2};
  % if Ghalves{1}(end) ~= 0
  %     Ghalves{1} = [Ghalves{1}; zeros(1,size(Ghalves{1},2))];
  %     if ~isempty(Ghalves{2})
  %         Ghalves{2} = [Ghalves{2}; zeros(1,size(Ghalves{2},2))];
  %     end
  % end
  
  % Check length versus requested
  if gtimeIn
      if length(Ghalves{1})*dt > gtime + dt
          warning('Requested gtime of %.2f too short. Increased to %.2f ms.', gtime, length(Ghalves{1})*dt)
      elseif (length(Ghalves{1})*dt < gtime + dt)
          % Fill with zeroes
          Nfill = round((gtime/dt)+1 - length(Ghalves{1}));
          Ghalves{1} = cat(1,zeros(Nfill,size(Ghalves{1},2)),Ghalves{1});
          if ~isempty(Ghalves{2})
              Ghalves{2} = cat(1,Ghalves{2},zeros(Nfill,size(Ghalves{1},2)));
          end
      end
  end

  % Set output
  out.GAll = G;
  out.Ghalves = Ghalves;
  if (sum(abs(out.Ghalves{1}(1,:))) + sum(abs(out.Ghalves{1}(end,:)))) > 0
      warning('Non-zero gradient value at beginning or end of waveform half 1')
  end
  if ~isempty(out.Ghalves{2}) && (sum(abs(out.Ghalves{2}(1,:))) + sum(abs(out.Ghalves{2}(end,:)))) > 0
      warning('Non-zero gradient value at beginning or end of waveform half 2')
  end
  
  % Compute spectra. Only include central 1 kHz
  specPower = fftshift(fft(cumsum(G)*dt,10*size(G,1)));
  specPower = specPower.*conj(specPower);
  specFreqs = linspace(-1000/dt/2,1000/dt/2, size(specPower,1)+1);
  specFreqs = specFreqs(1:end-1).';
  inds = abs(specFreqs) < 1000;
  out.specPower = specPower(inds,:);
  out.specFreqs = specFreqs(inds);
  indsPos = specFreqs>0;
  out.freqCentroid = sum(specPower(indsPos,:).*specFreqs(indsPos),1)./...
      sum(specPower(indsPos,:),1);
  
  % Compute b-matrix
  if brank > 2.5
      out.bmat = ...
          dirFact^2*[calcb(G(:,1),dt), calcb(G(:,1),dt,G(:,2)), calcb(G(:,1),dt,G(:,3));
                     calcb(G(:,2),dt,G(:,1)), calcb(G(:,2),dt), calcb(G(:,2),dt,G(:,3));
                     calcb(G(:,3),dt,G(:,1)), calcb(G(:,3),dt,G(:,2)), calcb(G(:,3),dt)];
  elseif brank > 1.5
      out.bmat = ...
          dirFact^2*[calcb(G(:,1),dt), calcb(G(:,1),dt,G(:,2)), 0;
                     calcb(G(:,2),dt,G(:,1)), calcb(G(:,2),dt), 0;
                     0, 0, 0];
  else
      out.bmat = [bvalOut, 0, 0; 0, 0, 0; 0, 0, 0];
  end
  
  % Conc grad terms
  cfac = 2*pi*42.576*0.008^2/(2*15.2)*dt/1000; % leads to conc factor roughly equaling phase at 0.8 cm from isocenter for a 15.2T magnet
  if ~isempty(Ghalves{2})
      out.conc = cfac*abs(Ghalves{2}.'*Ghalves{2} - (-Ghalves{1}.')*(-Ghalves{1}));
  else
      out.conc = 0;
  end
  out.concInfo = 'Conc grad provided as a matrix signifying direct and cross terms. Value is phase at 10 cm from isocenter on a 3T MRI.';
  
  if ~params.quiet && any(out.conc(:) > pi/10)
      warning('Large concomitant field term detected. If only xy term, STRONGLY recommended to scan in axial.')
      disp(out.conc)
  end
  
end



function [G, Ghalf] = genIsoF0_qmastrap(nHalf,Nsep,Nramp,params)
  % Because it's easier to compute, ss is assumed to be on Gx
  % NB: this is not quite right for SS grad inclusion, because it is
  % getting rotated too...
  if abs(params.refGrad(1)) > 0
    rmp = linspace(0,1,1+round(params.refGrad(3)/params.dt/1000))';
    rmp = rmp(1:end-1);
    Gsl = [rmp; ones(2*round(0.5*params.refGrad(2)/params.dt/1000),1); flip(rmp,1)];
    Gsl(end/2+1:end) = -Gsl(end/2+1:end); % spin echo
    Gsl = Gsl*params.refGrad(1)/params.Gmax;
    NrefG = length(Gsl);
    if mod(Nsep,2)
        error('Even Nsep assumed')
    end
  else
    Gsl = [];
    NrefG = 0;
  end
  % Assume ta = tb as a first guess
  tb = floor(nHalf*0.26); % Ratio found from qmastrap_makeLookupTable
  ta = floor((nHalf-tb)/2);
  Gy = [zeros(tb,1); makeTrap(ta,Nramp); -makeTrap(ta,Nramp)];
  Gx = [zeros(tb,1); makeTrap(2*ta,Nramp)];
  Gx_a = [Gx; zeros(Nsep/2-NrefG/2,1); Gsl; zeros(Nsep/2-NrefG/2,1); -flip(Gx,1)];
  kx_a = cumsum(Gx_a);
  byy = 2*sum(cumsum(Gy).^2);
  bxx = sum(kx_a.^2);
  while abs(bxx - byy)/byy > 1e-4
    % Scale bxx
    GxM = sqrt(byy/bxx);
    Gx = Gx*GxM;
    Gx_a = [Gx; zeros(Nsep/2-NrefG/2,1); Gsl; zeros(Nsep/2-NrefG/2,1); -flip(Gx,1)];
    kx_a = cumsum(Gx_a);
    bxx = sum(kx_a.^2);
  end
  % Need to find Gz amplitudes that nullify xz xterm and get right bzz
  kz1 = cumsum([makeTrap(tb,Nramp); zeros(4*ta+Nsep,1); -makeTrap(tb,Nramp)]);
  kz2 = cumsum([zeros(tb,1); -makeTrap(2*ta,Nramp); zeros(Nsep,1); makeTrap(2*ta,Nramp); zeros(tb,1)]);
  skxkz1 = sum(kz1.*kx_a);
  skxkz2 = sum(kz2.*kx_a);
  bxx = sum(kx_a.^2);
  % Find amplitde of Gz to get right bzz
  bzz = sum((kz1 - skxkz1/skxkz2*kz2).^2);
  Gz1M = sqrt(byy/bzz);
  Gz2M = -Gz1M*skxkz1/skxkz2; % This relation comes from bxz=0.
  % Finish building gradients
  Gz = [Gz1M*makeTrap(tb,Nramp); -Gz2M*makeTrap(2*ta,Nramp)];
  Ghalf{1} = [Gx,Gy,Gz];
  Ghalf{2} = -[-flip(Gx,1), flip(Gy,1), -flip(Gz,1)];
  G = [Ghalf{1}; zeros(Nsep,3); -Ghalf{2}];
  G(:,1) = Gx_a;
  % Rotate until Gx or Gz is maximized, or 45 deg (which ever comes first)
  for phi = pi/180*(45:-1:0)
    rotmat = [cos(phi) 0 -sin(phi); 0 1 0; sin(phi) 0 cos(phi)];
    G2 = (rotmat*G')';
    if (max(abs(G2(:,1))) < 1) || (max(abs(G2(tb+1:tb+2*ta,3))) < 1)
        G = G2;
        break;
    end
  end
  Ghalf{1} = [G(1:size(Ghalf{1},1),:); [0 0 0]]; 
  Ghalf{2} = [[0 0 0]; -G(1+size(Ghalf{2},1)+Nsep:end,:)]; 
end

function [G, Ghalf] = genIsoF0_cardiacInspired(nHalf,Nsep,Nramp,params)
  if abs(params.refGrad(1)) > 0
    rmp = linspace(0,1,1+round(params.refGrad(3)/params.dt/1000))';
    rmp = rmp(1:end-1);
    Gsl = [rmp; ones(2*round(0.5*params.refGrad(2)/params.dt/1000),1); flip(rmp,1)];
    Gsl(end/2+1:end) = -Gsl(end/2+1:end); % spin echo
    Gsl = Gsl*params.refGrad(1)/params.Gmax;
    NrefG = length(Gsl);
    if mod(Nsep,2)
        error('Even Nsep assumed')
    end
  else
    Gsl = [];
    NrefG = 0;
  end
  nHalf0 = nHalf;
  nHalf = nHalf-1; % enables forcing grads to zero 
  ta = floor(nHalf/2);
  GzEnds = makeTrap(nHalf,Nramp);
  GzMid = [zeros(Nsep/2-NrefG/2,1); Gsl; zeros(Nsep/2-NrefG/2,1)];
  Gx = [makeTrap(ta,Nramp); -makeTrap(ta,Nramp)];
  Gx = [Gx; zeros(Nsep+(2*nHalf-4*ta),1); -Gx];
  options = optimoptions('fsolve','Display','none');
  deldurR = 0.01;
  durRstart = 0.1;
  for durR = durRstart:deldurR:1
    tb = floor(durR*nHalf);
    try
        pars_opt = fsolve(@(pars) createGyCost(pars,tb,Nsep,nHalf,GzEnds,GzMid), [1,1], options);
    catch
        pars_opt = [0 0];
    end
    if pars_opt(2) > 1
      if durR == durRstart
          error('Could not find iso waveform; try lowering durRstart');
      end
      % Stop when the two lobes are close to the same amp
      tb = floor((durR-deldurR)*nHalf);
      pars_opt = fsolve(@(pars) createGyCost(pars,tb,Nsep,nHalf,GzEnds,GzMid), [1,1], options);
      break;
    end
  end
  if durR == 1
      error('Could not find iso waveform');
  end
  [~, Gy, Gz] = createGyCost(pars_opt,tb,Nsep,nHalf,GzEnds,GzMid);
  % Get scaling correct
  if max(abs(Gy)) > 1
    error('Iso Gy scaling incorrect');
  end
  kx = cumsum(Gx);
  kz = cumsum(Gz);
  Gx = Gx*sqrt(sum(kz.^2)/sum(kx.^2));
  % Finish building gradients
  Ghalf{1} = [[Gx(1:nHalf),Gy(1:nHalf),Gz(1:nHalf)]; [0,0,0]];
  Ghalf{2} = [-[Gx(nHalf+Nsep+1:end),Gy(nHalf+Nsep+1:end),Gz(nHalf+Nsep+1:end)]; [0,0,0]];
  %G = [Ghalf{1}; zeros(Nsep,3); -Ghalf{2}];
  G = [Gx, Gy, Gz];
  % Function for fsolve above
  function [resid,Gy,Gz] = createGyCost(pars,tb,Nsep,nHalf,GzEnds,GzMid) % pars = [amp of lobe1, ratio of lobe2 amp/lobe1 amp]
    Gz = [pars(1)*GzEnds; GzMid; -pars(1)*GzEnds];
    Gy = [makeTrap(tb,Nramp); -pars(2)*makeTrap(nHalf-tb,Nramp)];
    Gy2 = [pars(2)*makeTrap(nHalf-tb,Nramp); -makeTrap(tb,Nramp)];
    %Gy = [Gy; zeros(Nsep,1); -flip(Gy,1)];
    Gy = [Gy; zeros(Nsep,1); Gy2];
    kx = cumsum(Gz);
    ky = cumsum(Gy);
    resid = [sum(ky.^2)-sum(kx.^2);
      sum(kx.*ky)];
  end
end

function [G, Ghalf] = genIsoF0_spectIso(nHalf,Nsep,Nramp)
  ta = floor(nHalf/4);
  bipolarBase = [makeTrap(ta,Nramp); -makeTrap(ta,Nramp)];
  Ghalf{1} = [[bipolarBase;bipolarBase],...
    [bipolarBase;bipolarBase],...
    [bipolarBase;-bipolarBase]];
  Ghalf{2} = [[bipolarBase;-bipolarBase],...
    [-bipolarBase;bipolarBase],...
    [bipolarBase;bipolarBase]];
  G = [Ghalf{1}; zeros(Nsep,3); -Ghalf{2}];
end

function [Gopt, Ghalves, shift] = genSTE_SpecIsotropic(basewf, Nsep, dt)

% Normalize
Ghalf = basewf{1} ./ max(basewf{1});

firstNZ = find(Ghalf ~= 0, 1, 'first');
shift   = find(Ghalf == 0 & (1:numel(Ghalf))' > firstNZ, 1, 'first');

pad = zeros(shift,1); sep = zeros(Nsep,1);

% Construct base waveforms
Gx_half1 = [pad; Ghalf];
Gx_half2 = [Ghalf; pad];

Gx_base = [Gx_half1; sep; Gx_half2];
Gy_base = [Ghalf; pad; sep; pad; Ghalf];
Gz_base = [Ghalf; pad; sep; pad; -Ghalf];

% Modulation masks
mask_x = makeMask(Gx_base);
mask_y = makeMask(Gy_base);

idx_x = find(mask_x > 0.05);
idx_y = find(mask_y > 0.05);

Nx = numel(idx_x); Ny = numel(idx_y);

% Optimize
x0 = ones(Nx + Ny,1);
opts = optimoptions('fminunc','Display','off','Algorithm','quasi-newton','MaxIterations',300);
x_opt = fminunc(@costfun, x0, opts);

% Apply modulation
[Gx_mod, Gy_mod] = applyModulation(x_opt);
Gz_mod = Gz_base;

% Ensure each gradient will contribute the same b-value
bz = calcb(-Gz_mod, dt);

Gx_mod = Gx_mod * sqrt(bz / calcb(-Gx_mod, dt));
Gy_mod = Gy_mod * sqrt(bz / calcb(-Gy_mod, dt));

% Enforce max amplitude <= 1
scale = min(1, 1/max(abs([Gx_mod; Gy_mod; Gz_mod])));

Gx_mod = scale * Gx_mod;
Gy_mod = scale * Gy_mod;
Gz_mod = scale * Gz_mod;

Gopt = [Gx_mod, Gy_mod, Gz_mod];

% Create Ghalves for waveform file
Gsep = length(Gx_half1) + Nsep + 1;

Ghalves{1} = Gopt(1:length(Gx_half1), :);
Ghalves{2} = -Gopt(Gsep:end, :);

    function [Gx, Gy] = applyModulation(x)
        mx = ones(size(Gx_base));
        my = ones(size(Gy_base));
        mx(idx_x) = x(1:Nx);
        my(idx_y) = x(Nx+1:end);
        Gx = Gx_base .* (1 + (mx - 1).*mask_x);
        Gy = Gy_base .* (1 + (my - 1).*mask_y);
    end

    function c = costfun(x)
        [Gx, Gy] = applyModulation(x);

        kx = cumsum(Gx);
        ky = cumsum(Gy);
        kz = cumsum(Gz_base);

        ctxy = sum(kx .* ky);
        ctxz = sum(kx .* kz);
        ctyz = sum(ky .* kz);

        penalty = 1e11 * (kx(end)^2 + ky(end)^2 + kz(end)^2 );
        c = ctxy^2 + ctxz^2 + ctyz^2 + penalty;
    end

    function m = makeMask(G)
        win = gausswin(21);
        win = win / max(win);
        m = conv(double(abs(G) > 1e-4), win, 'same');
        m = max(m, 0.05);
    end
end

function params = setDefaults(params)
  if (~isfield(params,'freqSearchMode')) || isempty(params.freqSearchMode)
    % To achieve desired b-value for OGSE/FTB, when b-value is too low for single period, the algorithm will:
    %   0: reduce frequency
    %   1: add periods
    params.freqSearchMode = 0;
  end
  if (~isfield(params,'tsep')) || isempty(params.tsep)
    params.tsep = 8;
  end
  if (~isfield(params,'Smax')) || isempty(params.Smax)
    % 185 us ramptime for Bruker xmr
    % 100 us ramptime for Bruker grad insert
    params.Smax = 333; % AC84
  end
  if (~isfield(params,'Gmax')) || isempty(params.Gmax)
    params.Gmax = 72; % AC84
  end
  if (~isfield(params,'dt')) || isempty(params.dt)
    params.dt = 20e-3; % time resolution in msec
  end
  if ~isfield(params,'isotypef')
    params.isotypef = 'new1';
  end
  if ~isfield(params,'steTypef0')
    % 0: rotated trapezoidal QMAS (currently implemented on 3T and 7T). 
    %    - no gradient moment cross terms, so channels can be permuted. May be useful for averaging out diffusion time anisotropy
    % 1: more efficient scheme, inspired by https://onlinelibrary.wiley.com/doi/full/10.1002/nbm.4213
    %    - has gradient moment cross terms between Gx and Gy, so gradient channels cannot be swapped (otherwise concomitant grad errors)
    % 2: quite innefficient, but perfectly isotropic when considering diffusion frequency content
    params.steTypef0 = 0;
  end
  if ~isfield(params,'refGrad')
      %   refGrad = [gradAmp [mT/m], gradFlatTopDur [ms], rampDur [ms]]. e.g., in bruker
        %       diffWaveform sequence, look at RefSliceGrad, RefPul.Length,
        %       riseTime on single parameter tab
      % Only used for isotropic encoding
      params.refGrad = [0 0 0];
  end
  if ~isfield(params,'quiet')
      params.quiet = false;
  end
  if (~isfield(params,'OGSEtype')) || isempty(params.OGSEtype)
    params.OGSEtype = 1; % Default to FTB
  end
  if (~isfield(params,'brank3Scale')) || isempty(params.brank3Scale)
    params.brank3Scale = 'single'; 
  end
end

function b = calcb(G,dt,G2)
  % G in mt/m, dt in ms, b in s/mm2
  gam = 2*pi*42.576e6; 
  k = gam*cumsum(G/1000,1)*dt/1000; 
  if nargin<3 || isempty(G2)
    b = dt/1000*sum(k.*k,1)/1e6; 
  else
    k2 = gam*cumsum(G2/1000,1)*dt/1000; 
    b = dt/1000*sum(k.*k2,1)/1e6; 
  end
end

function [G, Ghalves] = genFTB(Nramp, Nsep, freq, dt, Nextra)
% KB - function for generating the frequency tuned bipolar (FTB) OGSE.
% freq in Hz, dt in ms
% Extra lobes can be added via Nextra
    T = ((1000/freq)*(1/dt) - Nsep - 2*Nramp)/2; % Flat-top time for lobe by 180. Excludes ramps
    Te = round((1000/freq)*(1/dt)/2) - 2*Nramp; % Flat-top time for each extra lobe. 
    trapT = makeTrap(round(T)+2*Nramp,Nramp);
    trapE1 = makeTrap(round(Te)+2*Nramp,Nramp);
    trapE = [];
    sgnV = -1;
    for n=1:Nextra
        trapE = cat(1,trapE,sgnV*trapE1);
        sgnV = -sgnV;
    end
    
    % Find time for first lobe using binary search
    DurMin = 0; % flat top time
    DurMax = T;
    Dur = (1/2)*(-2*T - Nsep - 7*Nramp + sqrt(8*T^2 + 8*T*Nsep + Nsep^2 + 32*T*Nramp + 14*Nsep*Nramp + 33*Nramp^2)); % Duration for FTB, which changes if Nextra>0
    Dur = round(Dur);
    nit = 0;
    while DurMax - DurMin > 1
        trap1 = makeTrap(round(Dur)+2*Nramp,Nramp);
        Ghalves{1} = [trap1; trapE; sgnV*trapT; 0];
        Ghalves{2} = [sgnV*trapT; sgnV*trapE; trap1; 0];
        G = [-Ghalves{1}; zeros(Nsep,1); Ghalves{2}];
        if sum(cumsum(G)) < 0
            DurMax = Dur;
        else
            DurMin = Dur;
        end
        Dur = round(0.5*(DurMax + DurMin));
        nit = nit+1;
        if nit>1000
            error('Could not find FTB gradient')
        end
    end
    
end

function [G, Ghalves] = genOGSE(Nramp, Nsep, freq, dt, Nextra)
% function for generating standard OGSE.
% freq in Hz, dt in ms
% Extra lobes can be added via Nextra
    T = round(((1000/freq)*(1/dt) - 4*Nramp)/2); 
    Dur = ceil(0.5*(T+Nramp) - Nramp); % To get half area of one lobe
    AmpD = 0.5*(T+Nramp) / (Dur + Nramp);
    trap1 = AmpD*makeTrap(round(Dur)+2*Nramp,Nramp);
    trap2 = makeTrap(round(T)+2*Nramp,Nramp);
    trapE = [];
    sgnV = 1;
    for n=1:Nextra
        trapE = cat(1,trapE,sgnV*trap2);
        sgnV = -sgnV;
    end
    Ghalves{1} = [-trap1; trapE; sgnV*trap2; -sgnV*trap1; 0];
    Ghalves{2} = [];
    G = [-Ghalves{1}; zeros(Nsep,1); Ghalves{1}];
end

function trap = makeTrap(ntotal,nramp)
  ramp = linspace(0,1,nramp+1);
  ramp1 = ramp(1:end-1).';
  ramp2 = flip(ramp(2:end),2).';
  ntop = ntotal - 2*nramp;
  if ntop<0
    error('Requested trap too short')
  end
  trap = [ramp1; ones(ntotal-2*nramp,1); ramp2];
end


function [G, Ghalves] = genFreqLTE(Nramp, Nsep, freq, dt, gtime)

% Prelminaries
Nside = round(gtime/dt);

% Try lowest possible frequency: PGSE
trap1 = makeTrap(Nside,Nramp);
G = [trap1; zeros(Nsep,1); -trap1; 0];
centMin = getCentroid(G,dt);
if centMin > freq
    error('requested centroid impossible. Requested = %.1f. Minimum = %.1f\n', ...
        freq, centMin)
end

% Increase frequency, checking if we've gotten to the max
centValPre = centMin;
for N1 = 2*Nramp:(Nside-2*Nramp-1)
    trap1 = makeTrap(N1,Nramp);
    trap2 = makeTrap(Nside-N1,Nramp);
    G = [-trap1; trap2; zeros(Nsep,1); -trap2; trap1; 0];
    [centVal, specPower, specFreqs]  = getCentroid(G,dt);
    if centVal >= freq
        % figure; plot(specFreqs, specPower);
        break;
    end
    if centVal < centValPre
        error('requested centroid impossible. Requested = %.1f. Maximum = %.1f\n', ...
        freq, centValPre)
    end
    centValPre = centVal;
end

% Prepare output
Ghalves = {[-trap1; trap2; 0], [trap2; -trap1; 0]};

end

function [fCent, specPower, specFreqs] = getCentroid(G,dt)
    specPower = fftshift(fft(cumsum(G)*dt,10*size(G,1)));
    specPower = specPower.*conj(specPower);
    specFreqs = linspace(-1000/dt/2,1000/dt/2, size(specPower,1)+1);
    specFreqs = specFreqs(1:end-1).';
    inds = abs(specFreqs) < 1000;
    specPower = specPower(inds,:);
    specFreqs = specFreqs(inds);
    indsPos = specFreqs>0;
    fCent = sum(specPower(indsPos,:).*specFreqs(indsPos),1)./...
        sum(specPower(indsPos,:),1);
end
