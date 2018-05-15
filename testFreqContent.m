run('~/code/baronRecon/addMatlabPath') % For plotn

Npad = 5;
Nper = 4;
params.iso = 1;
params.ndir = 0;

%f>0
freq = 60;
G = OGSE_GradGen(freq,Nper,params);
G0 = G.G{1};

sp = fftshift(fft(cumsum(G0,1),Npad*size(G0,1),1));
sp = sp(round(Npad*size(G0,1)*0.499):round(Npad*size(G0,1)*0.501),:);
figure, plotn(abs(sp))
thet = pi/4;
rot = [1 0 0; 0 cos(thet) -sin(thet); 0 sin(thet) cos(thet)]; % Just rotate between y and z.
G1 = G0*rot;
sp1 = fftshift(fft(cumsum(G1,1),Npad*size(G0,1),1));
sp1 = sp1(round(Npad*size(G0,1)*0.499):round(Npad*size(G0,1)*0.501),:);
figure, plotn(abs(sp1))


%f=0
freq = 0;
G = OGSE_GradGen(freq,Nper,params);
G0 = G.G{1};

sp = fftshift(fft(cumsum(G0,1),Npad*size(G0,1),1));
sp = sp(round(Npad*size(G0,1)*0.499):round(Npad*size(G0,1)*0.501),:);
figure, plotn(abs(sp))
thet = pi/4;
rot = [1 0 0; 0 cos(thet) -sin(thet); 0 sin(thet) cos(thet)]; % Just rotate between y and z.
G1 = G0*rot;
sp1 = fftshift(fft(cumsum(G1,1),Npad*size(G0,1),1));
sp1 = sp1(round(Npad*size(G0,1)*0.499):round(Npad*size(G0,1)*0.501),:);
figure, plotn(abs(sp1))
