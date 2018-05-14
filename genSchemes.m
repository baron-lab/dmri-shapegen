% Objective: have one cosine and one square waveform with equal b, and
%   investigate signal dep as cylinder radius is changed.
addpath('../')

clear params
params.niso = 1;
params.ndir = 0;
params.Gmax = 300;
params.Smax = 400;
params.tsep = 6;
params.dt = 1e-6;
params.isotype = 'FAMEDcos';

f = 60;
params.f = f;
params.Np = 6;

params.shape = 'cos';
outc = OGSE_GradGen(params);
b = outc.b;
saveGforCamino('cos_f60.scheme', outc.G, params.dt);

params.shape = 'box';
outb = OGSE_GradGen(params);
Gb = outb.G{1}*sqrt(b/outb.b);
saveGforCamino('trap_f60.scheme', Gb, params.dt);

params.f = 0;
params.ttotal = 1000*params.Np/(2*f);
out0 = OGSE_GradGen(params);
G0 = out0.G{1}*sqrt(b/out0.b);
saveGforCamino('trap_f0.scheme', G0, params.dt);



% FAMDEDcos in cylinders
clear params
f = 60;
params.Gmax = 300;
params.Smax = 400;
params.tsep = 6;
params.dt = 1e-6;
params.niso = 1;
params.ndir = 0;
params.f = f;
params.Np = 6;
params.shape = 'cos';

% My approach
outB = OGSE_GradGen(params);
saveGforCamino('isoBaron_x.scheme', outB.G, params.dt);
Gt = outB.G{1};
Gt(:,1) = outB.G{1}(:,3);
Gt(:,3) = outB.G{1}(:,1);
saveGforCamino('isoBaron_z.scheme', Gt, params.dt);
% FAMEDcos
params.isotype = 'FAMEDcos';
outF = OGSE_GradGen(params);
saveGforCamino('isoFcos_x.scheme', outB.G, params.dt);
Gt = outF.G{1};
Gt(:,1) = outF.G{1}(:,3);
Gt(:,3) = outF.G{1}(:,1);
saveGforCamino('isoFcos_z.scheme', Gt, params.dt);
