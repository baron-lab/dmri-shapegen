
rt = 185; % 185 us risetime of xmr
params.Gmax = 350;
params.Smax = params.Gmax/rt*1000;
params.niso = 0;
params.ndir = 4;
params.dt = 1e-5;
dvec = [0 0 1];

%%% OGSE Seq1 - (200, 140, 100, 60, 40, 0), tetrahedral
% TODO: make OGSE set generation a fcn
% TODO: figure out extension needed in virtual machine
% OGSE, 200 Hz
f = [200 140 100 60 40];
np = 10*f/f(1);
bfact = zeros(1,length(f));
dvec = [1 1 1];
g_ind1 = 1;
clear Gall
for n=1:length(f)
  out = OGSE_GradGen(f(n), np(n), params);
  G = [out.GhalfLin; 0; 0];
  bfact(n) = out.b(1)/(params.Gmax/1000).^2;
  g_ind = length(G);
  if g_ind>g_ind1
    g_ind1 = g_ind;
    Gdur = round(g_ind1*params.dt*1000);
  end
  Gall{n} = [G,G,G];
end
% PGSE
params.ttotal = 2*params.dt*(g_ind1-2)*1000;
out = OGSE_GradGen(0, [], params);
Gall{end+1} = [out.GhalfLin,out.GhalfLin,out.GhalfLin];
f = cat(2,f,0);
np = cat(2,np,0);
bfact = cat(2,bfact,out.b(1)/(params.Gmax/1000).^2);
for n=1:length(Gall)
  G = Gall{n};
  if size(G,1) < g_ind1
    G = cat(1,G,zeros(g_ind1-size(G,1),3));
  end
  filename = sprintf('OGSE_dur%d_f%d_n%d', Gdur, f(n), np(n));
  saveBrukerWaveform(filename,G,params.dt,bfact(n),dvec,rt);
end


% OGSE Seq2 - (160,120,80,60,40), 6 direction
params.ndir = 6;
out = OGSE_GradGen(160, 8, params);
bfact = out.b(1)/(params.Gmax/1000).^2;


% TODO: develop new isotropic method
