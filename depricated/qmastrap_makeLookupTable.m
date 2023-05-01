function [tb_over_Nhalf, phiAll] = qmastrap_makeLookupTable
% The end result is that there is only a very narrow range of ratios that
% come out. tb/Nhalf = 0.26 would likely work for anything.

    params.Gmax = 70;
    params.dt = 1e-6;
    nHalf = 0.030/params.dt; % Number of points on one half of 180
    NsepAll = round(linspace(nHalf/20,2*nHalf,10)); % TODO: maybe need a log scale?
    slewAll = linspace(50,500,10);
    tb_over_Nhalf = zeros(length(NsepAll),length(slewAll));
    phiAll = zeros(length(NsepAll),length(slewAll));
    for n1 = 1:length(NsepAll)
        Nsep = NsepAll(n1);
        for n2 = 1:length(slewAll)
            slew = slewAll(n2);
            % Assume ta = tb as a first guess, then do binary search
            tb = round(nHalf/3); % tb is time for initial lobe
            ta = floor((nHalf-tb)/2);
            tbmin = 0;
            tbmax = tb;
            params.Smax = slew;
            nit = 0;
            dev = inf;
            tbdiff = inf;
            while (abs(dev) > 0.01) && (tbdiff > 0) % one percent tolerance for G
                [G,~,phiAll(n1,n2)] = genIsoF0_qmastrap(Nsep,ta,tb,params);
                dev = 1-max(abs(G(1:tb,3)));
                if dev>0
                    tbmax = tb;
                else
                    tbmin = tb;
                end
                tbnew = round((tbmin+tbmax)/2);
                tbdiff = abs(tbnew-tb);
                tb = tbnew;
                ta = floor((nHalf-tb)/2);
                nit = nit+1;
                if nit>1000
                    error('More than 1000 iterations')
                end
            end
            tb_over_Nhalf(n1,n2) = tb/(tb+2*ta);
        end
    end

end

function [G, Ghalf, phi] = genIsoF0_qmastrap(Nsep,ta,tb,params)
    Gy = [zeros(tb,1); makeTrap(ta,params); -makeTrap(ta,params)];
    Gx = [zeros(tb,1); makeTrap(2*ta,params)];
    Gx_a = [Gx; zeros(Nsep,1); -flip(Gx,1)];
    kx_a = cumsum(Gx_a);
    byy = 2*sum(cumsum(Gy).^2);
    GxM = sqrt(byy/sum(kx_a.^2));
    Gx = Gx*GxM;
    kx_a = kx_a*GxM;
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
    Ghalf{2} = [-flip(Gx,1), flip(Gy,1), -flip(Gz,1)];
    G = [Ghalf{1}; zeros(Nsep,3); Ghalf{2}];
    % Rotate until Gx or Gz is maximized, or 45 deg (which ever comes first)
    for phi = pi/180*(1:45)
        rotmat = [cos(phi) 0 -sin(phi); 0 1 0; sin(phi) 0 cos(phi)];
        G2 = (rotmat*G')';
        if (max(abs(G2(:,1))) > 1) || (max(abs(G2(tb+1:tb+2*ta,3))) > 1)
            phi = phi - pi/180;
            break;
        end
    end
    rotmat = [cos(phi) 0 -sin(phi); 0 1 0; sin(phi) 0 cos(phi)];
    G = (rotmat*G')';
  end

  function trap =  makeTrap(ntotal,params)
    nramp = ceil(params.Gmax/params.Smax/1000/params.dt);
    ramp = linspace(0,1,nramp+1);
    ramp1 = ramp(1:end-1).';
    ramp2 = flipdim(ramp(2:end),2).';
    ntop = ntotal - 2*nramp;
    if ntop<0
      error('Requested trap too short')
    end
    trap = [ramp1; ones(ntotal-2*nramp,1); ramp2];
  end