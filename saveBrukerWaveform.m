function [GdurLin, GdurIso] = saveBrukerWaveform(arg1,G,dt,dvec)

GdurLin = [];
GdurIso = [];

% Overloaded function. arg1 can either be a filename for saving, or a
% struct that is outputted from OGSE_GradGen
if isstruct(arg1)
    tsep = arg1.params.tsep;
    filenamebase = sprintf('_tsep%dp%d_b%d', floor(tsep), round(10*(tsep-floor(tsep))), round(max(arg1.b)));
    if ~isempty(arg1.GhalfLin)
        GdurLin = size(arg1.GhalfLin,1)*arg1.params.dt*1000;
        filename = sprintf('ogse_f%d_dur%d%s', arg1.freq, round(GdurLin*1000), filenamebase);
        subfunc(filename,arg1.GhalfLin,arg1.params.dt,[1 0 0]);
        % Always save a basic trapezoid waveform of same duration
        subfunc(sprintf('pgse_dur%d',round(1000*GdurLin)),[1 0 0],GdurLin/1000,[1 0 0]);
    end
    if ~isempty(arg1.GhalfIso)
        GdurIso = size(arg1.GhalfIso{1},1)*arg1.params.dt*1000;
        filename = sprintf('iso_f%d_dur%d%s', arg1.freq, round(GdurIso*1000), filenamebase);
        subfunc(filename,arg1.GhalfIso,arg1.params.dt,[0 0 0]);
        % Always save a basic pgse waveform of same duration
        subfunc(sprintf('pgse_dur%d',round(1000*GdurIso)),[1 0 0],GdurIso/1000,[1 0 0]);
    end
    if ~isempty(arg1.GhalfDDE)
        warning('DDE not saved because not recommended for single spin echo')
    end
else
    filename = arg1;
    if nargin<4
      dvec = [0 0 1];
    end
    if nargin<5
      % Use XMR gradient as limiter
      risetimelim = 185; % microseconds
    end
    subfunc(filename,G,dt,dvec);
end


end

function subfunc(filename,G,dt,dvec)
    bfact = [];

    % Get user
    if ismac || isunix
      username = getenv('USER');
    elseif ispc
      username = getenv('username');
    else
      error('Unknown system')
    end

    % Normalize
    if iscell(G)
      if (size(G{1},1) ~= size(G{2},1)) || (length(G) > 2)
        error('G improperly defined')
      end
      maxG = max(max(abs(G{1}(:))), max(abs(G{2}(:))));
      nG = size(G{1},1);
      G{1} = G{1}./maxG;
      G{2} = G{2}./maxG;
      if size(G{1},2) < 3
          G{1} = cat(2,G{1}, zeros(nG,3-size(G{1},2)));
          G{2} = cat(2,G{2}, zeros(nG,3-size(G{2},2)));
      end
    else
      G = G./max(abs(G(:)));
      nG = size(G,1);
      if size(G,2) < 3
          G = cat(2, G, zeros(nG,3-size(G,2)));
      end
    end

    % Error checks
    if dt<11e-6
      error('Time sampling must be 11us or greater')
    end
    if iscell(G)
      tmp = [abs(diff(G{1},1,1)); abs(diff(G{2},1,1))];
    else
      tmp = abs(diff(G,1,1));
    end
    tmp = tmp(:);
    if ~isempty(tmp)
        minEquivRiseTime = floor(10^6*dt/max(tmp(:))/sqrt(3)); % divide by sqrt(3) for worst case scenario
        fprintf('saveBrukerWaveform: Max slew is equivalent to single channel risetime (0 to max G) of %f microseconds\n', minEquivRiseTime);
        filename = sprintf('%s_rampTime%d', filename, minEquivRiseTime);
    end
    
    % Open file and add first line
    fid = fopen( filename, 'wt' );
    fprintf( fid, 'VERSION: GRADIENT_WAVEFORM\n');

    % Add preamble
    fprintf(fid, '##TITLE= Custom DTI Waveform\n');
    fprintf(fid, '##JCAMP-DX= 5.00 Bruker JCAMP library\n');
    fprintf(fid, '##DATA TYPE= Shape Data\n');
    fprintf(fid, '##ORIGIN= BaronLab\n');
    fprintf(fid, '##OWNER= %s\n', username);
    fprintf(fid, '##DATE= %s\n', datestr(now,'mm-dd-yy'));
    fprintf(fid, '##TIME= %s\n', datestr(now,'HH:MM:SS'));
    if ~isempty(bfact)
      fprintf(fid, '##BFACTOR= %f\n', bfact);
    end
    fprintf(fid, '##NPOINTS= %d\n', nG);
    fprintf(fid, '##DURATION= %f\n', nG*dt);
    fprintf(fid, '##DIRECTIONVEC= %d %d %d\n', dvec);
    fprintf(fid, '##XYDATA= (T X Y Z)\n');

    % Add gradient shape
    if iscell(G)
      fprintf(fid, '%f %f %f\n', G{1}');
      fprintf(fid, '##XYDAT2= (T X Y Z)\n');
      fprintf(fid, '%f %f %f\n', G{2}');
    else
      fprintf(fid, '%f %f %f\n', G');
    end

    % Add last line
    fprintf(fid, '##END\n');
    fclose(fid);
    
end
