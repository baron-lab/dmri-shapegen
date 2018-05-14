% The purpose of this is to determine if Gaussian approximations hold as
% oscillation freq is increased for typical clinical params
% TODO: add in f=0 case

addpath('../')

Nb = 6;
doComps = 1;
D0 = 1.6; % Intrinsic diffusion coefficient = D0 * 10^-9 m^2/s

% Run simulation for substrates, saving traj files
savepath = '/media/cbaron/baron1_local1/cbaron/data/camino/';

% Basic Sim params
Nwalk = 100000;
Ntime = 3000;

% Cylinders params
volRatio = 0.75;
rad = 1;
sep = 2*rad*sqrt(pi/(6*tan(pi/6)*volRatio));

% Sim commands
cmd0 = sprintf('datasynth -walkers %d -tmax %d -p 0.0 -voxels 1 -diffusivity %.1fE-9 ', Nwalk, Ntime, D0);
cmdF = [cmd0, '-substrate empty -initial uniform'];
cmdCI = [cmd0,  sprintf('-initial intra -geometry cylinder -packing HEX -cylinderrad %.2fE-6 -cylindersep %.2fE-6 ', rad, sep)];
cmdCE = [cmd0,  sprintf('-initial extra -geometry cylinder -packing HEX -cylinderrad %.2fE-6 -cylindersep %.2fE-6 ', rad, sep)];

% Gradient waveform params
bmax = 10000; % max b to simulate.
df = 15;
fVals = df*[0,2:6];
params.niso = 1;
params.ndir = 4;
params.shape = 'box';
params.Gmax = 300;
params.Smax = 400;
params.tsep = 6;
params.ttotal = 1.5*1000/(2*df); % Time for diff grad on one side
params.dt = 1e-6;
nAll=1;

% Savenames for output
svname_b = sprintf('_D%d_W%d_T%d_G%d_S%d', round(10*D0), round(Nwalk/1000), Ntime, round(params.Gmax), round(params.Smax));
svnameF = ['Free', svname_b];
svnameCI = [sprintf('CylI_R%d_V%d', round(rad), round(100*volRatio)), svname_b];
svnameCE = [sprintf('CylE_R%d_V%d', round(rad), round(100*volRatio)), svname_b];

% Set up params for each freq
clear bAll fAll savenameAll*
for f = fVals
  params.f = f;
  params.Np = f/df;
  out = OGSE_GradGen(params);
  G_b = [];
  b_mat = [];
  if max(out.b) > 10000
    out.G = cellfun(@(x)x*sqrt(10000/max(out.b)), out.G, 'UniformOutput', 0);
    out.b_mat = cellfun(@(x)x*sqrt(10000/max(out.b)), out.b_mat, 'UniformOutput', 0);
  end
  for nb = 1:Nb
    G_t = cellfun(@(x)x*sqrt(nb/Nb), out.G, 'UniformOutput', 0); % Linear scaling of b
    G_b = [G_b;G_t]; % append all b together
    b_mat = [b_mat; cellfun(@(x)x*nb/Nb, out.b_mat, 'UniformOutput', 0)];
  end
  saveGforCamino(sprintf('tmp%d.scheme', f), G_b, params.dt);
  bAll{nAll} = b_mat;
  fAll(nAll) = f;
  savenameAllF{nAll} = ['results/', svnameF, sprintf('_F%d.bfloat',f)];
  savenameAllCI{nAll} = ['results/', svnameCI, sprintf('_F%d.bfloat',f)];
  savenameAllCE{nAll} = ['results/', svnameCE, sprintf('_F%d.bfloat',f)];
  nAll = nAll+1;
end

% Use a parfor, because camino is not multithreaded
if doComps
  parfor nf = 1:length(fVals)
    system([cmdF, sprintf(' -schemefile tmp%d.scheme > %s', fVals(nf), savenameAllF{nf})]);
    system([cmdCI, sprintf(' -schemefile tmp%d.scheme > %s', fVals(nf), savenameAllCI{nf})]);
    system([cmdCE, sprintf(' -schemefile tmp%d.scheme > %s', fVals(nf), savenameAllCE{nf})]);
  end
end

% Extract Camino output
dataF = zeros(1+Nb*(params.niso+params.ndir), length(savenameAllF));
dataCI = zeros(1+Nb*(params.niso+params.ndir), length(savenameAllCI));
dataCE = zeros(1+Nb*(params.niso+params.ndir), length(savenameAllCE));
for n=1:length(savenameAllF)
  fid = fopen(savenameAllF{n});
  dataF(:,n) = fread(fid, inf, 'float', 0, 'b');
  fclose(fid);
  fid = fopen(savenameAllCI{n});
  dataCI(:,n) = fread(fid, inf, 'float', 0, 'b');
  fclose(fid);
  fid = fopen(savenameAllCE{n});
  dataCE(:,n) = fread(fid, inf, 'float', 0, 'b');
  fclose(fid);
end


save(sprintf('data_R%d_G%d', rad, params.Gmax), 'data*', 'bAll', 'fAll', 'Nb', 'fVals')
