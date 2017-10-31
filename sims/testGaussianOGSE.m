% The purpose of this is to determine if Gaussian approximations hold as
% oscillation freq is increased for typical clinical params
% TODO: add in f=0 case

Nb = 6;

% Run simulation for substrates, saving traj files
savepath = '/media/cbaron/baron1_local1/cbaron/data/camino/';

% Free diffusion
name_f = 'free_Dur15_walk100_tmax3';
if ~exist([savepath, name_f, '.traj'], 'file')
  cmd = sprintf('datasynth -walkers 100000 -tmax 3000 -p 0.0 -voxels 1 -initial uniform -duration 0.15 -trajfile %s.traj',...
    [savepath,name_f] );
  system(cmd);
end

% Cylinders
volRatio = 0.75;
rad = 5;
sep = 2*rad*sqrt(pi/(6*tan(pi/6)*volRatio));
name_5e = sprintf('cylRadExtra%d_Vol%d_Dur15_walk100_tmax3', rad, volRatio*100);
if ~exist([savepath, name_5e, '.traj'], 'file')
  cmd = 'datasynth -walkers 100000 -tmax 3000 -p 0.0 -voxels 1 -initial extra -duration 0.15 ';
  cmd = sprintf('%s-geometry cylinder -packing HEX -cylinderrad %.2fE-6 -cylindersep %.2fE-6', cmd, rad, sep);
  cmd = [cmd, sprintf(' -trajfile %s.traj', [savepath,name_5e])];
  system(cmd);
end
name_5i = sprintf('cylIntraRad%d_Vol%d_Dur15_walk100_tmax3', rad, volRatio*100);
if ~exist([savepath, name_5i, '.traj'], 'file')
  cmd = 'datasynth -walkers 100000 -tmax 3000 -p 0.0 -voxels 1 -initial intra -duration 0.15 ';
  cmd = sprintf('%s-geometry cylinder -packing HEX -cylinderrad %.2fE-6 -cylindersep %.2fE-6', cmd, rad, sep);
  cmd = [cmd, sprintf(' -trajfile %s.traj', [savepath,name_5i])];
  system(cmd);
end


niso = 1;
ndir = 4;
addpath('../')
df = 15;
fVals = df*[0,2:6];
shape = 'box';
Gmax = 80;
Smax = 400;
tsep = 6;
ttotal = 1.5*1000/(2*df); % Time for diff grad on one side
nAll=1;
clear bAll fAll savenameAll*
for f = fVals
  Np = f/df;
  [b, G, dt] = OGSE_GradGen(f,niso,ndir,Np,shape,Gmax,Smax,tsep,ttotal);
  for nb = 1:Nb
    G_b = G;
    for nG=1:length(G)
      G_b{nG} = G{nG}*sqrt(nb/Nb); % Linear scaling of b
    end
    % Run camino simulation
    saveGforCamino('myscheme.scheme', G_b, dt);
    bnet = sum(b,2)*nb/Nb/10^6;
    saveAdd = sprintf('_f%d_b%d', f, round(max(bnet)));
    bAll{nAll} = bnet;
    fAll(nAll) = f;

    savenameAllF{nAll} = [name_f, saveAdd, '.bfloat'];
    cmd = sprintf('scan -trajfile %s.traj -schemefile myscheme.scheme > %s.bfloat', [savepath,name_f], [name_f, saveAdd]);
    system(cmd);

    savenameAll5i{nAll} = [name_5i, saveAdd, '.bfloat'];
    cmd = sprintf('scan -trajfile %s.traj -schemefile myscheme.scheme > %s.bfloat', [savepath,name_5i], [name_5i, saveAdd]);
    system(cmd);
    savenameAll5e{nAll} = [name_5e, saveAdd, '.bfloat'];
    cmd = sprintf('scan -trajfile %s.traj -schemefile myscheme.scheme > %s.bfloat', [savepath,name_5e], [name_5e, saveAdd]);
    system(cmd);

    nAll = nAll+1;
  end
end

dataFree = zeros(niso+ndir, length(savenameAllF));
data5i = zeros(niso+ndir, length(savenameAll5i));
data5e = zeros(niso+ndir, length(savenameAll5e));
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

save data data* bAll fAll
