%load data_R10_G80
load data_R10_G300

ndir = length(bAll{1})/Nb;
bAllnet = zeros(length(bAll),ndir,Nb);

names = {'dataF','dataCI','dataCE'};
figure
for nn = 1:length(names)
  eval(sprintf('data_t = %s;',names{nn}));
  for nf = 1:length(bAll)
    for nd = 1:length(bAll{1})
      bAllnet(nf,nd) = sum(diag(bAll{nf}{nd}));
    end
  end
  % isotropic
  for nf = 1:length(fAll)
    subplot(2,3,nn)
    S = log10([data_t(1,1); data_t(2:ndir:end,nf)]/data_t(1,1));
    plot([0;squeeze(bAllnet(nf,1,:))], S);
    hold('all')
  end
  % Linear
  for nf = 1:length(fAll)
    subplot(2,3,3+nn)
    S = 0;
    for n=2:ndir
      S = S + 1/(ndir-1)*data_t(n+1:ndir:end,nf);
    end
    S = log10([data_t(1,1); S]/data_t(1,1));
    plot([0;squeeze(bAllnet(nf,1,:))], S);
    hold('all')
  end

end
