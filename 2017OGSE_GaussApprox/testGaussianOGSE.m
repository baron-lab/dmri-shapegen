% The purpose of this is to determine if Gaussian approximations hold as
% oscillation freq is increased for typical clinical params
% TODO: add in f=0 case

Nb = 6;
doComps = 1;
diff = '1.6E-9';

% Run simulation for substrates, saving traj files
savepath = '/media/cbaron/baron1_local1/cbaron/data/camino/';

% Free diffusion
% name_f = 'free_Dur15_walk100_tmax3';
% if ~exist([savepath, name_f, '.traj'], 'file')
%   cmd = sprintf('datasynth -walkers 100000 -tmax 3000 -p 0.0 -voxels 1 -initial uniform -duration 0.15 -trajfile %s.traj',...
%     [savepath,name_f] );
%   system(cmd);
% end

% Cylinders
volRatio = 0.75;
rad = 10;
sep = 2*rad*sqrt(pi/(6*tan(pi/6)*volRatio));
% name_5e = sprintf('cylRadExtra%d_Vol%d_Dur15_walk100_tmax3', rad, volRatio*100);
% if ~exist([savepath, name_5e, '.traj'], 'file')
%   cmd = 'datasynth -walkers 100000 -tmax 3000 -p 0.0 -voxels 1 -initial extra -duration 0.15 ';
%   cmd = sprintf('%s-geometry cylinder -packing HEX -cylinderrad %.2fE-6 -cylindersep %.2fE-6', cmd, rad, sep);
%   cmd = [cmd, sprintf(' -trajfile %s.traj', [savepath,name_5e])];
%   system(cmd);
% end
% name_5i = sprintf('cylIntraRad%d_Vol%d_Dur15_walk100_tmax3', rad, volRatio*100);
% if ~exist([savepath, name_5i, '.traj'], 'file')
%   cmd = 'datasynth -walkers 100000 -tmax 3000 -p 0.0 -voxels 1 -initial intra -duration 0.15 ';
%   cmd = sprintf('%s-geometry cylinder -packing HEX -cylinderrad %.2fE-6 -cylindersep %.2fE-6', cmd, rad, sep);
%   cmd = [cmd, sprintf(' -trajfile %s.traj', [savepath,name_5i])];
%   system(cmd);
% end


cmd0 = sprintf('datasynth -walkers 100000 -tmax 3000 -p 0.0 -voxels 1 -schemefile tmp.scheme -diffusivity %s ', diff);
cmdF = [cmd0, '-substrate empty -initial uniform'];
cmdCI = [cmd0,  sprintf('-initial intra -geometry cylinder -packing HEX -cylinderrad %.2fE-6 -cylindersep %.2fE-6', rad, sep)];
cmdCE = [cmd0,  sprintf('-initial extra -geometry cylinder -packing HEX -cylinderrad %.2fE-6 -cylindersep %.2fE-6', rad, sep)];

addpath('../')
df = 15;
fVals = df*[0,2:6];
%fVals = df*[2:6];
params.niso = 1;
params.ndir = 4;
params.shape = 'box';
params.Gmax = 80;
params.Smax = 400;
params.tsep = 6;
params.ttotal = 1.5*1000/(2*df); % Time for diff grad on one side
params.dt = 1e-6;
nAll=1;
clear bAll fAll savenameAll*
for f = fVals
  params.f = f;
  params.Np = f/df;
  out = OGSE_GradGen(params);
  G_b = [];
  b_mat = [];
  for nb = 1:Nb
    G_t = cellfun(@(x)x*sqrt(nb/Nb), out.G, 'UniformOutput', 0); % Linear scaling of b
    G_b = [G_b;G_t]; % append all b together
    b_mat = [b_mat; cellfun(@(x)x*nb/Nb, out.b_mat, 'UniformOutput', 0)];
  end
  % Run camino simulation
  saveGforCamino('tmp.scheme', G_b, params.dt);
  saveAdd = sprintf('_f%d', f);cmd0 = 'datasynth -walkers 100000 -tmax 3000 -p 0.0 -voxels 1 -schemefile tmp.scheme -diffusivity %s ';
  -substrate empty -initial uniform';
  bAll{nAll} = b_mat;
  fAll(nAll) = f;

  savenameAllF{nAll} = ['results/', name_f, saveAdd, '.bfloat'];
  savenameAll5i{nAll} = ['results/', name_5i, saveAdd, '.bfloat'];
  savenameAll5e{nAll} = ['results/', name_5e, saveAdd, '.bfloat'];
  if doComps
    cmd = sprintf('scan -trajfile %s.traj -schemefile tmp.scheme > %s', [savepath,name_f], savenameAllF{nAll});
    system(cmd);
    cmd = sprintf('scan -trajfile %s.traj -schemefile tmp.scheme > %s', [savepath,name_5i], savenameAll5i{nAll});
    system(cmd);
    cmd = sprintf('scan -trajfile %s.traj -schemefile tmp.scheme > %s', [savepath,name_5e], savenameAll5e{nAll});
    system(cmd);
  end

  nAll = nAll+1;
end

dataFree = zeros(1+Nb*(params.niso+params.ndir), length(savenameAllF));
data5i = zeros(1+Nb*(params.niso+params.ndir), length(savenameAll5i));
data5e = zeros(1+Nb*(params.niso+params.ndir), length(savenameAll5e));
for n=1:length(savenameAllF)
  fid = fopen(savenameAllF{n});
  dataFree(:,n) = fread(fid, inf, 'float', 0, 'b');
  fclose(fid);
  fid = fopen(savenameAll5i{n});
  data5i(:,n) = fread(fid, inf, 'float', 0, 'b');
  fclose(fid);
  fid = fopen(savenameAll5e{n});
  data5e(:,n) = fread(fid, inf, 'float', 0, 'b');
  fclose(fid);
end

save data data* bAll fAll Nb fVals
