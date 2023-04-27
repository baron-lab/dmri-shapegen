function out = genDiffGradWaveforms(params)
% [out] = OGSE_GradGen(params)
%
%  out = struct with all outputs
%
%  params: struct with fields (leave empty to populate with defaults):
%   bval = target b-value (s/mm^2) 
%   brank = target rank of b-tensor. e.g., use 3 for spherical tensor 
%           encoding (STE), or 1 for standard linear tensor encoding (LTE).
%           Must be one of {1,2,3}
%   freq = OGSE frequency (Hz)
%   dirFact = scaling factor of net grad based on dir scheme. e.g., a 4
%             direction tetrahedral scheme has a factor of sqrt(3), and a 6
%             direction efficient scheme has a factor of sqrt(2).
%   tsep = time between two diff grad waveforms, for 180 pulse (ms)
%   Gmax = max single channel grad (mT/m)
%   Smax = max net slew (T/m/s)

% TODO:
%   - output should have the two separate waveforms with tsep removed and
%   180 NOT accounted for (for saving for bruker), as well as full array
%   with tsep and 180 accounted for (for simulations)

% OLD
%   Nper = total number of periods over both sides of 180
%   niso = number of isotropic weighted scans
%   ndir = number of linear direction scans (distributed on sphere)
%   ndde = number of 2D encoded DDE directions (direction is normal to the 2 dims of encoding)
%   Gmax = max grad (mT/m)
%   Smax = max slew (T/m/s)
%   tsep = time for 180 pulse (ms)
%   shape = gradient shape for OGSE. One of {'trap' (default),'box','cos'}
%   ttotal = total time available for diff grads (both sides of 180 added together). Only used for f=0 (otherwise its defined by Np and f) (ms)
%   OGSEtype = toggle 1 for low frequency dual loop method, 0 for nomral OGSE (default); currently requires niso = 0;
%   refGrad = [gradAmp [mT/m], gradFlatTopDur [ms], rampDur [ms]]. e.g., in bruker
%       diffWaveform sequence, look at RefSliceGrad, RefPul.Length,
%       riseTime on single parameter tab.
%       ONLY used for isotropic encoding

  % Set any missing inputs
  if nargin < 1
    params = [];
  end
  params = setDefaults(params);

  % Error checking
  if (params.freq > 0) && (params.brank > 2)
    error('params.freq > 0 and params.brank > 2 are not compatible.')
  end
  
  % Determine risetime [ms]
  rtime = Gmax*dirFact/Smax;
  if params.brank > 1
      % There may be some simultaneous ramping for brank > 1, so reduce max
      % single channel slew.
      rtime = rtime*sqrt(2);
  end



  % Set values based on scheme (or lack thereof)
  params = setScheme(params);
  
  % scale slew by sqrt(3) to prevent slew overruns when waveforms are
  % rotated
  params.Smax = params.Smax/sqrt(3);

  % Define constants
  gam = 2*pi*42.576e6;
  dt = params.dt;
  GhalfIso = [];
  GhalfDDE = [];
  GhalfLin = [];
  
  % Define basic shapes
  if freq>0
    if freq<10
      warning('Very small requested frequency will lead to massive TE')
    end
    if (freq > 80) && (params.OGSEtype == 1) 
      warning('Dual loop diffusion scheme not recommended for frequencies above 80 Hz')
    end
    subLength = round(1/(4*freq)/dt);
  else
     % Make is so "halfPeriod" creates a lobe 1/6th allowed duration
     subLength = round(params.ttotal/(1000*12*dt));
  end
  switch params.shape
    case 'box'
      quarterPeriod1 = ones(subLength,1);
      quarterPeriod2 = quarterPeriod1;
      halfPeriod = ones(2*subLength,1);
      fullLobe = ones(6*subLength,1); % Only used when f=0
      halfLobe = ones(3*subLength,1);
    case 'trap'
      ramptime = ceil(params.Gmax/params.Smax/1000/dt/2)*2;
      ramp = linspace(0,1,ramptime+1);
      ramp1 = ramp(1:end-1).';
      ramp2 = flip(ramp(2:end),2).';
      if subLength-3*ramptime/2 < 0
        error('TODO: either have code account for long ramptime or change params')
      end
      quarterPeriod1 = [ramp1;ones(subLength-3*ramptime/2,1);ramp2];
      quarterPeriod2 = quarterPeriod1;
      halfPeriod = [ramp1;ones(2*subLength-2*ramptime,1);ramp2];
      fullLobe = [ramp1;ones(6*subLength-2*ramptime,1);ramp2]; % Only used when f=0
      halfLobe = [ramp1;ones(3*subLength-2*ramptime,1);ramp2];
      ddeLobe = [ramp1;ones(3*subLength-2*ramptime-(params.tsep/dt)/2,1);ramp2];
    case 'cos'
      t = linspace(0,pi/2,subLength+1).';
      t = t(1:end-1);
      quarterPeriod1 = cos(t);
      t = linspace(-pi/2,0,subLength+1).';
      t = t(1:end-1);
      quarterPeriod2 = cos(t);
      halfPeriod = [quarterPeriod2; quarterPeriod1];
      t = linspace(0,pi,6*subLength);
      fullLobe = cos(t);
    otherwise
      error('Unknown OGSE shape')
  end

  % Build waveforms
  Nsep = 2*round(0.5*params.tsep/1000/dt);
  G = cell(params.niso+params.ndir,1);
  ntot = 1;
  
  % isotropic
  numhalf = [];
  if params.niso>0
    if (freq==0)
      % Here Nsep is assumed to be the total time for diff grad.
      switch params.isotypef0
      case 0
        [Giso, GhalfIso] = genIsoF0_qmastrap(floor(params.ttotal/(1000*dt)/2),Nsep,params);
      case 1
        [Giso, GhalfIso] = genIsoF0_cardiacInspired(floor(params.ttotal/(1000*dt)/2),Nsep,params);
      case 2
        [Giso, GhalfIso] = genIsoF0_spectIso(floor(params.ttotal/(1000*dt)/2),Nsep,params);
      end
    else
      [Giso, GhalfIso] = params.isofcn(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Nper);
    end
    numhalf = cat(1,numhalf,round(length(Giso)/2));
  end
  for n=1:params.niso
    G{ntot} = Giso;
    ntot = ntot+1;
    numhalf = cat(1,numhalf,round(length(Giso)/2));
  end

  % dde
  if params.ndde
    if (freq>0)
      error('dde not coded for freq>0')
    end
    GbaseDDE = [zeros(2*Nsep+4*length(ddeLobe),1),...
      [ddeLobe; zeros(Nsep,1); -ddeLobe; zeros(Nsep+2*length(ddeLobe),1)],...
      [zeros(Nsep+2*length(ddeLobe),1); ddeLobe; zeros(Nsep,1); -ddeLobe]];
    GhalfDDE = GbaseDDE(1:2*length(halfLobe),:);
    numhalfDDE = 2*length(halfLobe);
    % Make length same as isotropic
    if params.niso > 0
      GbaseDDE = [GbaseDDE; zeros(size(Giso,1)-size(GbaseDDE,1),1)];
    end
  end

  % linear: create base waveform that will be projected to different directions
  if freq==0
    % TODO: make b an input, so that this can be designed properly.
    Gbase = [fullLobe; zeros(Nsep,1); -fullLobe];
    GhalfLin = fullLobe;
    numhalflin = length(fullLobe);
    if 0 %params.niso>0
      % Make b same as isotropic
      Gfact = sqrt(sum(cumsum(Giso(:,1)).^2)/sum(cumsum(Gbase(:,1)).^2));
      Gbase = Gfact*Gbase;
    end
  elseif params.OGSEtype == 1 % dual loop low freq method
    [Gbase, GhalfLin] = dualLoop(ramp1, ramp2, Nsep, freq, dt);
    numhalflin = length(GhalfLin{1});
  else % Normal OGSE
    NperLin = Nper + (params.niso>0); % There's room for an extra period if iso is used
    [Gbase, GhalfLin] = genCos(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,NperLin);
    numhalflin = length(GhalfLin);
  end
  % Make length same as isotropic
  if params.niso > 0
    Gbase = [Gbase; zeros(size(Giso,1)-size(Gbase,1),1)];
  end

  % Add in DDE directions
  if params.ndde
    dirs = getDirs(params.ndde,params.scheme);
    for nd=0:(params.ndde-1)
      % Get unit vector
      uv = dirs(nd+1,:)'/sqrt(sum(dirs(nd+1,:).^2));
      % Find rotation matrix
      if isequal(uv, [1; 0; 0]) || isequal(uv, [-1; 0; 0])
        R = eye(3);
      end
      v = cross([1;0;0],uv);
      v = [0 -v(3) v(2); v(3) 0 -v(1); -v(2) v(1) 0];
      c = dot([1;0;0],uv);
      R = eye(3) + v + v*v/(1+c);
      G{ntot+nd} = (R*(GbaseDDE.')).';
    end
    ntot = ntot+params.ndde;
    numhalf = cat(1,numhalf,repmat(numhalfDDE,[params.ndde,1]));
  end

  % Add in linear directions
  if params.ndir
    dirs = getDirs(params.ndir,params.scheme);
    for nd=0:(params.ndir-1)
      G{ntot+nd} = [Gbase*dirs(nd+1,1), Gbase*dirs(nd+1,2), Gbase*dirs(nd+1,3)];
    end
    ntot = ntot+params.ndir;
    numhalf = cat(1,numhalf,repmat(numhalflin,[params.ndir,1]));
    out.lindirs = dirs;
  end

  % If both iso and linear together, scale grads to get consistent b.
  if (params.niso>0 && params.ndir>0) || (params.niso>0 && params.ndde>0) ||...
      (params.ndde>0 && params.ndir>0)
    b = zeros(length(G),1);
    for n=1:length(G)
      k = cumsum(G{n},1);
      b_mat = k'*k;
      b(n) = sum(diag(b_mat));
    end
    out.bscale = zeros(length(G),1);
    for n=1:length(G)
      out.bscale(n) = sqrt(min(b)/b(n));
      G{n} = out.bscale(n)*G{n};
    end
  end

  % Switch G to SI units and compute b and spectral moments
  out.b_mat = cell(length(G),1);
  out.b_eig = zeros(length(G),3);
  out.b = zeros(length(G),1);
  for n=1:length(G)
    G{n} = G{n}*params.Gmax/1000; % SI units
    k = gam*cumsum(G{n},1)*dt;
    % Conc grad terms
    out.conc{n} = -G{n}(1:numhalf(n),:)'*G{n}(1:numhalf(n),:) + G{n}(numhalf(n)+1:end,:)'*G{n}(numhalf(n)+1:end,:);
    if (any(abs(out.conc{n}(:))>1e-10) && ~params.quiet)
        warning('Waveform has non-zero concomitant terms for array %d',n);
        disp(out.conc{n})
        if (0)
            figure;
            pairs = [1,1;2,2;3,3;1,2;1,3;2,3];
            for np=1:6
                subplot(6,1,np)
                plot(G{n}(:,pairs(np,1)).*G{n}(:,pairs(np,2)))
                ylabel(sprintf('axes %d, %d', pairs(np,1),pairs(np,2)));
                if np==1
                    title('phase from concomitant terms')
                end
            end
        end
    end
    % Spectral moments
    w = (-length(k):length(k)-1)/length(k)/(2*params.dt);
    dw = w(2)-w(1);
    kf = fftshift(fft(k,2*length(k)));
    m1 = repmat(sqrt(w.'), [1,3]).*kf;
    out.m1 = m1'*m1; out.m1 = out.m1*dw;
    m2 = repmat(w.', [1,3]).*kf;
    out.m2 = m2'*m2; out.m2 = out.m2*dw;
    % B matrices
    out.b_mat{n} = dt*(k'*k)/10^6; % s/mm^2
    out.b_eig(n,:) = eig(out.b_mat{n}); % s/mm^2
    out.b(n) = sum(diag(out.b_mat{n})); % s/mm^2
  end

  % Save outputs
  out.params = params;
  out.freq = freq;
  out.G = G;
  out.GhalfLin = [];
  if params.ndir > 0
    out.GhalfLin = GhalfLin;
  end
  out.GhalfIso = GhalfIso;
  out.GhalfDDE = GhalfDDE;

end

function [G, Ghalf] = genIsoBaron(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np)
  Ghalf = []; % TODO
  Gx = [quarterPeriod1;-halfPeriod;halfPeriod];
  Gy = [quarterPeriod1; -halfPeriod];
  sgnx = -1;
  sgny = 1;
  for n = 3:Np
    Gx = [Gx;sgnx*halfPeriod];
    Gy = [Gy;sgny*halfPeriod];
    sgnx = -sgnx;
    sgny = -sgny;
  end
  Gx = [Gx;sgnx*quarterPeriod2];
  Gy = [Gy;sgny*quarterPeriod2];
  Gz = Gy;
  % Add in second half and dead time
  Nq = length(halfPeriod)/2;
  Gx = [Gx;zeros(Nsep,1);Gx];
  Gy = [zeros(Nq,1);Gy;zeros(2*Nq+Nsep,1);Gy;zeros(Nq,1)];
  Gz = [zeros(Nq,1);Gz;zeros(2*Nq+Nsep,1);-Gz;zeros(Nq,1)];
  % Determine amplitude correction for Gx
  Gfact = sqrt(sum(cumsum(Gy).^2)/sum(cumsum(Gx).^2));
  G = [Gfact*Gx,Gy,Gz];
end

function [G, Ghalf] = genIsoF0_qmastrap(nHalf,Nsep,params)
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
  Gy = [zeros(tb,1); makeTrap(ta,params); -makeTrap(ta,params)];
  Gx = [zeros(tb,1); makeTrap(2*ta,params)];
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
  kz1 = cumsum([makeTrap(tb,params); zeros(4*ta+Nsep,1); -makeTrap(tb,params)]);
  kz2 = cumsum([zeros(tb,1); -makeTrap(2*ta,params); zeros(Nsep,1); makeTrap(2*ta,params); zeros(tb,1)]);
  skxkz1 = sum(kz1.*kx_a);
  skxkz2 = sum(kz2.*kx_a);
  bxx = sum(kx_a.^2);
  % Find amplitde of Gz to get right bzz
  bzz = sum((kz1 - skxkz1/skxkz2*kz2).^2);
  Gz1M = sqrt(byy/bzz);
  Gz2M = -Gz1M*skxkz1/skxkz2; % This relation comes from bxz=0.
  % Finish building gradients
  Gz = [Gz1M*makeTrap(tb,params); -Gz2M*makeTrap(2*ta,params)];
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
  Ghalf{1} = G(1:size(Ghalf{1},1),:); 
  Ghalf{2} = -G(1+size(Ghalf{1},1)+Nsep:end,:); 
end

function [G, Ghalf] = genIsoF0_cardiacInspired(nHalf,Nsep,params)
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
  ta = floor(nHalf/2);
  GzEnds = makeTrap(nHalf,params);
  GzMid = [zeros(Nsep/2-NrefG/2,1); Gsl; zeros(Nsep/2-NrefG/2,1)];
  Gx = [makeTrap(ta,params); -makeTrap(ta,params)];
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
  Ghalf{1} = [Gx(1:nHalf),Gy(1:nHalf),Gz(1:nHalf)];
  Ghalf{2} = -[Gx(nHalf+Nsep+1:end),Gy(nHalf+Nsep+1:end),Gz(nHalf+Nsep+1:end)];
  %G = [Ghalf{1}; zeros(Nsep,3); -Ghalf{2}];
  G = [Gx, Gy, Gz];
  % Function for fsolve above
  function [resid,Gy,Gz] = createGyCost(pars,tb,Nsep,nHalf,GzEnds,GzMid) % pars = [amp of lobe1, ratio of lobe2 amp/lobe1 amp]
    Gz = [pars(1)*GzEnds; GzMid; -pars(1)*GzEnds];
    Gy = [makeTrap(tb,params); -pars(2)*makeTrap(nHalf-tb,params)];
    Gy2 = [pars(2)*makeTrap(nHalf-tb,params); -makeTrap(tb,params)];
    %Gy = [Gy; zeros(Nsep,1); -flip(Gy,1)];
    Gy = [Gy; zeros(Nsep,1); Gy2];
    kx = cumsum(Gz);
    ky = cumsum(Gy);
    resid = [sum(ky.^2)-sum(kx.^2);
      sum(kx.*ky)];
  end
end

function [G, Ghalf] = genIsoF0_spectIso(nHalf,Nsep,params)
  ta = floor(nHalf/4);
  zbase = zeros(ta*2,1);
  bipolarBase = [makeTrap(ta,params); -makeTrap(ta,params)];
  Ghalf{1} = [[bipolarBase;bipolarBase],...
    [bipolarBase;bipolarBase],...
    [bipolarBase;-bipolarBase]];
  Ghalf{2} = [[bipolarBase;-bipolarBase],...
    [-bipolarBase;bipolarBase],...
    [bipolarBase;bipolarBase]];
  G = [Ghalf{1}; zeros(Nsep,3); -Ghalf{2}];
end

function [G, Ghalf] = genFamedCos(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np)
  Ghalf = []; % TODO
  Nq = length(quarterPeriod1) - 0.5*length(halfPeriod);
  Gx0 = [quarterPeriod1;-quarterPeriod2];
  Gx = Gx0;
  Gy = [quarterPeriod1; zeros(Nq,1); -halfPeriod];
  sgny = 1;
  for n = 3:Np
    Gx = [Gx;Gx0];
    Gy = [Gy; zeros(2*Nq,1); sgny*halfPeriod];
    sgny = -sgny;
  end
  Gx = [Gx;Gx0];
  Gy = [Gy; zeros(Nq,1); sgny*quarterPeriod2];
  Gz = Gy;
  % Add in second half
  Gx = [Gx;zeros(Nsep,1);Gx];
  Gy = [Gy;zeros(Nsep,1);Gy];
  Gz = [Gz;zeros(Nsep,1);-Gz];
  G = [Gx,Gy,Gz];
  % Correct anisotropic b, which can happen for trapezoidal grads.
  b = sum(cumsum(G).^2);
  fact = sqrt(b(1)/b(2));
  G(:,2) = G(:,2)*fact;
  G(:,3) = G(:,3)*fact;
end

function [G, Ghalf] = genCos(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np)
  G = [quarterPeriod1; -halfPeriod];
  s = 1;
  for n = 3:Np
    G = [G;s*halfPeriod];
    s = -s;
  end
  G = [G;s*quarterPeriod2];
  Ghalf = G;
  G = [-G;zeros(Nsep,1);G];
end

function [G, Ghalf] = dualLoop(rampu, rampd, tsep, freq, dt)
% KB - function for generating the dual loop OGSE 
tramp = length(rampu);
T = ((1/freq)*(1/dt) - tsep + 2*length(rampu))/2;
Dur = (1/2)*(-2*T - tsep - 7*tramp + sqrt(8*T^2 + 8*T*tsep + tsep^2 + 32*T*tramp + 14*tsep*tramp + 33*tramp^2));
halfPeriod = [-rampu; -ones(round(T), 1); -rampd];
firstPeriod = [rampu; ones(round(Dur), 1); rampd];
Ghalf{1} = [firstPeriod; halfPeriod];
Ghalf{2} = flip(Ghalf{1});
G = [-Ghalf{1}; zeros(tsep,1); Ghalf{2}];
end

function b = calcb(G,dt)
  gam = 2*pi*42.576e6;
  k = gam*cumsum(G)*dt;
  b = dt*sum(k.*k);
end


function params = setScheme(params)
  switch params.scheme
  case {'x','y','z'}
    params.ndir = 1;
  end
  switch params.isotypef
  case 'FAMEDcos'
    params.isofcn = @(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np) genFamedCos(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np);
  case 'new1'
    params.isofcn = @(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np) genIsoBaron(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np);
  end
end

function dirs = getDirs(ndir,scheme)
  switch ndir
  case 0
  case 1
      switch scheme
      case 'x'
        dirs = [1 0 0];
      case 'y'
        dirs = [0 1 0];
      case 'z'
        dirs = [0 0 1];
      end
  case 4
    dirs = [1 1 1;...
      1 1 -1;...
      1 -1 1;...
      -1 1 1];
  case 6
    % icosahedral. see  https://doi.org/10.1002/mrm.27959
    % See also: ISMRM 2022 abstract 0514. Can be used for rapid ufa with actual MK computation
    c1 = sqrt((5-sqrt(5))/10);
    c2 = sqrt((5+sqrt(5))/10);
    dirs = [0, c1, c2;
    0, c1, -c2;
    c1, c2, 0;
    c1, -c2, 0;
    c2, 0, c1;
    -c2, 0 , c1];
    dirs = dirs/max(abs(dirs(:)));
    %dirs = [1 1 0;...
    %  1 -1 0;...
    %  0 1 1;...
    %  0 1 -1;...
    %  1 0 1;...
    %  1 0 -1];
  case 9
    c1 = 1/sqrt(2);
    dirs = [1, 0, 0;
        0, c1, c1;
        0, c1, -c1;
        0, 1, 0;
        c1, 0, c1;
        c1, 0 , -c1;
        0, 0, 1;
        c1, c1, 0;
        c1, -c1, 0];
  case 15
    dirs = [0.049	-0.919	-0.391;
      0.726	0.301	-0.618;...
      -0.683	0.255	-0.684;...
      0.845	-0.502	-0.186;...
      -0.730	-0.619	-0.288;...
      -0.051	0.039	0.998;...
      -0.018	0.871	-0.491;...
      -0.444	0.494	0.747;...
      -0.989	-0.086	-0.116;...
      -0.470	-0.855	0.221;...
      0.412	0.400	0.819;...
      -0.552	0.790	-0.267;...
      -0.123	-0.477	0.871;...
      -0.848	0.141	0.510;...
      -0.341	-0.788	-0.512];
  otherwise
    warning('TODO: code arbitrary # directions using electrostatic repulsion. Using mrtrix for now')
    pathOrig = getenv('LD_LIBRARY_PATH');
    setenv('LD_LIBRARY_PATH','')
    cmd = sprintf('dirgen -cartesian -force %d tmp.txt', ndir);
    [status, output] = system(cmd);
    if status
        fprintf(['mrtrix dirgen failed. Could be due to it trying to use a matlab version of a shared library. ',...
        'To fix, make an exclude directory where offending file lives and move it into it. The offending '....
        'file will be identified in below dirgen error message if this is the case.\n'])
        error(output)
    end
    dirs = zeros(ndir,3);
    nline=1;
    f = fopen('tmp.txt','r');
    while ~feof(f)
        tline = fgetl(f);
        if ~contains(tline,'#')
            dirs(nline,:) = sscanf(tline,'%f');
            nline = nline+1;
        end
    end
    fclose(f);
    setenv('LD_LIBRARY_PATH', pathOrig);
  end
end

function trap = makeTrap(ntotal,params)
  nramp = ceil(params.Gmax/params.Smax/1000/params.dt);
  ramp = linspace(0,1,nramp+1);
  ramp1 = ramp(1:end-1).';
  ramp2 = flip(ramp(2:end),2).';
  ntop = ntotal - 2*nramp;
  if ntop<0
    error('Requested trap too short')
  end
  trap = [ramp1; ones(ntotal-2*nramp,1); ramp2];
end

function params = setDefaults(params)
  if (~isfield(params,'freq')) || isempty(params.freq)
    params.freq = 0;
  end
  if (~isfield(params,'nper')) || isempty(params.nper)
    params.nper = 2;
  end
  if (~isfield(params,'niso')) || isempty(params.niso)
    params.niso = 1;
  end
  if (~isfield(params,'niso')) || isempty(params.niso)
    params.niso = 1;
  end
  if (~isfield(params,'ndir')) || isempty(params.ndir)
    params.ndir = 6;
  end
  if (~isfield(params,'ndde')) || isempty(params.ndde)
    params.ndde = 0;
  end
  if (~isfield(params,'tsep')) || isempty(params.tsep)
    params.tsep = 8;
  end
  if (~isfield(params,'ttotal')) || isempty(params.ttotal)
    params.ttotal = 60;
  end
  if (~isfield(params,'Smax')) || isempty(params.Smax)
    % 185 us ramptime for Bruker xmr
    % 100 us ramptime for Bruker grad insert
    params.Smax = 333; % AC84
  end
  if (~isfield(params,'Gmax')) || isempty(params.Gmax)
    params.Gmax = 72; % AC84
  end
  if (~isfield(params,'shape')) || isempty(params.shape)
    params.shape = 'trap';
  end
  if (~isfield(params,'dt')) || isempty(params.dt)
    params.dt = 20e-6; % time resolution in sec
  end
  if ~isfield(params,'scheme')
    params.scheme = params.ndir; % Allows for named schemes with multiple f,b, etc.
  end
  if ~isfield(params,'isotypef')
    params.isotypef = 'new1';
  end
  if ~isfield(params,'isotypef0')
    % 0: rotated trapezoidal QMAS (currently implemented on 3T and 7T). 
    %    - no gradient moment cross terms, so channels can be permuted. May be useful for averaging out diffusion time anisotropy
    % 1: more efficient scheme, inspired by https://onlinelibrary.wiley.com/doi/full/10.1002/nbm.4213
    %    - has gradient moment cross terms between Gx and Gy, so gradient channels cannot be swapped (otherwise concomitant grad errors)
    % 2: quite innefficient, but perfectly isotropic when considering diffusion frequency content
    params.isotypef0 = 0;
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
    params.OGSEtype = 0; % Default to normal OGSE 
  end
end
