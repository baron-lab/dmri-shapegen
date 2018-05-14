function [out] = OGSE_GradGen(params)
% [out] = OGSE_GradGen(params)
%
%  out = struct with all outputs
%  params: struct with fields:
%   f = OGSE frequency (Hz)
%   Np = number of periods per side of 180 deg pulse
%   Gmax = max grad (mT/m)
%   Smax = max slew (T/m/s)
%   tsep = time for 180 pulse (ms)
%   shape = gradient shape. One of {'trap','box','cos'}
%   ttotal = time available for diff grads on each side of 180. Only used for f=0 (otherwise its defined by Np and f) (ms)

  % Set any missing fields
  params = setDefaults(params);

  % Set values based on scheme (or lack thereof)
  params = setScheme(params);

  % Define constants
  gam = 2*pi*42.576e6;
  dt = params.dt;

  % Define basic shapes
  if params.f>0
    if params.f<10
      warning('Very small requested frequency will lead to massive TE')
    end
    switch params.shape
      case 'box'
        quarterPeriod1 = ones(round(1/(4*params.f)/dt),1);
        quarterPeriod2 = quarterPeriod1;
        halfPeriod = ones(2*round(1/(4*params.f)/dt),1);
      case 'cos'
        t = linspace(0,pi/2,round(1/(4*params.f)/dt)+1).';
        t = t(1:end-1);
        quarterPeriod1 = cos(t);
        t = linspace(-pi/2,0,round(1/(4*params.f)/dt)+1).';
        t = t(1:end-1);
        quarterPeriod2 = cos(t);
        halfPeriod = [quarterPeriod2; quarterPeriod1];
      otherwise
        error('Unknown OGSE shape')
    end
  end

  % Build waveforms
  Nsep = round(params.tsep/1000/dt);
  Ntotal = round(params.ttotal/1000/dt);
  G = cell(params.niso+params.ndir,1);
  ntot = 1;
  % isotropic
  if params.niso>0
    if (params.f==0)
      % Here Nsep is assumed to be the total time for diff grad.
      Giso = genIsoF0(Nsep,Ntotal,params.shape,params.Gmax,params.Smax,dt);
    else
      Giso = params.isofcn(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,params.Np);
    end
  end
  for n=1:params.niso
    G{ntot} = Giso;
    ntot = ntot+1;
  end
  % linear
  if params.f==0
    % TODO: make b an input, so that this can be designed properly.
    Gbase = [ones(Ntotal,1); zeros(Nsep,1); -ones(Ntotal,1)];
    if params.niso>0
      % Make b same as isotropic
      Gfact = sqrt(sum(cumsum(Giso(:,1)).^2)/sum(cumsum(Gbase(:,1)).^2));
      Gbase = Gfact*Gbase;
    end
  else
    Gbase = genCos(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,params.Np);
  end
  % Make length same as isotropic
  if params.niso > 0
    Gbase = [Gbase; zeros(size(Giso,1)-size(Gbase,1),1)];
  end
  switch params.scheme
  case 'x'
    G{ntot} = [Gbase, zeros(length(Gbase),1), zeros(length(Gbase),1)];
  case 'y'
    G{ntot} = [zeros(length(Gbase),1), Gbase, zeros(length(Gbase),1)];
  case 'z'
    G{ntot} = [zeros(length(Gbase),1), zeros(length(Gbase),1), Gbase];
  case 4
    G{ntot} = [Gbase, Gbase, Gbase];
    G{ntot+1} = [Gbase, Gbase, -Gbase];
    G{ntot+2} = [Gbase, -Gbase, Gbase];
    G{ntot+3} = [-Gbase, Gbase, Gbase];
    ntot = ntot+4;
  end

  % Switch G to SI units and compute b
  out.b_mat = cell(length(G),1);
  out.b_eig = zeros(length(G),3);
  out.b = zeros(length(G),1);
  for n=1:length(G)
    G{n} = G{n}*params.Gmax/1000; % SI units
    k = gam*cumsum(G{n},1)*dt;
    out.b_mat{n} = dt*(k'*k)/10^6; % s/mm^2
    out.b_eig(n,:) = eig(out.b_mat{n}); % s/mm^2
    out.b(n) = sum(diag(out.b_mat{n})); % s/mm^2
  end

  % Save outputs
  out.params = params;
  out.G = G;

end

function G = genIsoBaron(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np)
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
  Nq = length(quarterPeriod1);
  Gx = [Gx;zeros(Nsep,1);Gx];
  Gy = [zeros(Nq,1);Gy;zeros(2*Nq+Nsep,1);Gy;zeros(Nq,1)];
  Gz = [zeros(Nq,1);Gz;zeros(2*Nq+Nsep,1);-Gz;zeros(Nq,1)];
  % Determine amplitude correction for Gx
  Gfact = sqrt(sum(cumsum(Gy).^2)/sum(cumsum(Gx).^2));
  G = [Gfact*Gx,Gy,Gz];
end

function G = genFamedCos(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np)
  Gx0 = [quarterPeriod1;-quarterPeriod2];
  Gx = Gx0;
  Gy = [quarterPeriod1; -halfPeriod];
  sgny = 1;
  for n = 3:Np
    Gx = [Gx;Gx0];
    Gy = [Gy;sgny*halfPeriod];
    sgny = -sgny;
  end
  Gx = [Gx;Gx0];
  Gy = [Gy;sgny*quarterPeriod2];
  Gz = Gy;
  % Add in second half
  Gx = [Gx;zeros(Nsep,1);Gx];
  Gy = [Gy;zeros(Nsep,1);Gy];
  Gz = [Gz;zeros(Nsep,1);-Gz];
  G = [Gx,Gy,Gz];
end

function G = genCos(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np)
  G = [quarterPeriod1; -halfPeriod];
  s = 1;
  for n = 3:Np
    G = [G;s*halfPeriod];
    s = -s;
  end
  G = [G;s*quarterPeriod2];
  G = [G;zeros(Nsep,1);G];
end

function G = genIsoF0(Nsep,Ntotal,shape,Gmax,Smax,dt)
  Gmax = Gmax/1000; % change to Si
  Nslew = Gmax/Smax/dt;
  switch shape
  case 'box'
    findG_lobe = @(x,Nslew) ones(x,1);
  otherwise
    error('Unknown shape')
  end
  % Find relative durations using binary search
  N1up = round(Ntotal/2); % N1 = duration of one lobe of bipolar
  N1 = N1up;
  G = findG_lobe(N1,Nslew);
  b1 = 4*sum(cumsum(G).^2);
  b2 = 0;
  N1dn = 0;
  N2 = 0;
  while abs(b1-b2)/(b1+b2) > 1e-3
    if b1>b2
      Ntup = N1;
      N1 = round((N1+N1dn)/2);
    else
      N1dn = N1;
      N1 = round((N1up+N1)/2);
    end
    G = findG_lobe(N1,Nslew);
    b1 = 4*sum(cumsum(G).^2);
    N2 = round(Ntotal-2*N1);
    G = findG_lobe(N2,Nslew);
    G = [G; zeros(Nsep,1); -G];
    b2 = sum(cumsum(G).^2);
  end
  G = [[findG_lobe(N1,Nslew); -findG_lobe(N1,Nslew); zeros(2*N2+Nsep,1); findG_lobe(N1,Nslew); -findG_lobe(N1,Nslew)],...
    [findG_lobe(N1,Nslew); -findG_lobe(N1,Nslew); zeros(2*N2+Nsep,1); -findG_lobe(N1,Nslew); findG_lobe(N1,Nslew)],...
    [zeros(2*N1,1); findG_lobe(N2,Nslew); zeros(Nsep,1); -findG_lobe(N2,Nslew); zeros(2*N1,1)]];
end

function b = calcb(G,dt)
  gam = 2*pi*42.576e6;
  k = gam*cumsum(G)*dt;
  b = dt*sum(k.*k);
end

function params = setDefaults(params)
  if (~isfield(params,'niso')) || isempty(params.niso)
    params.niso = 0;
  end
  if (~isfield(params,'ndir')) || isempty(params.ndir)
    params.ndir = 0;
  end
  if (~isfield(params,'tsep')) || isempty(params.tsep)
    params.tsep = 6;
  end
  if (~isfield(params,'tsep')) || isempty(params.tsep)
    params.tsep = 6;
  end
  if (~isfield(params,'ttotal')) || isempty(params.ttotal)
    params.ttotal = 0;
  end
  if (~isfield(params,'Smax')) || isempty(params.Smax)
    params.Smax = 350; % AC84
  end
  if (~isfield(params,'Gmax')) || isempty(params.Gmax)
    params.Gmax = 70; % AC84
  end
  if (~isfield(params,'shape')) || isempty(params.shape)
    params.shape = 'box';
  end
  if (~isfield(params,'Np')) || isempty(params.Np) || (params.Np<2)
    if params.Np<2
      warning('params.Np was < 2. Setting to 2.')
    end
    params.Np = 2;
  end
  if (~isfield(params,'dt')) || isempty(params.dt)
    params.dt = 1e-6; % time resolution in sec
  end
  if ~isfield(params,'scheme')
    params.scheme = params.ndir; % Allows for named schemes with multiple f,b, etc.
  end
  if ~isfield(params,'isotype')
    params.isotype = 'new1';
  end
end

function params = setScheme(params)
  switch params.scheme
  case {'x','y','z'}
    params.ndir = 1;
  end
  switch params.isotype
  case 'FAMEDcos'
    params.isofcn = @(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np) genFamedCos(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np);
  case 'new1'
    params.isofcn = @(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np) genIsoBaron(quarterPeriod1,quarterPeriod2,halfPeriod,Nsep,Np);
  end
end
