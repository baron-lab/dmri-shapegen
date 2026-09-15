function saveBrukerWaveform(filename,G,dt,sep)
    % filename: self explanatory
    % G: gradient waveform. Cell array for having different waveform on
    %    each side of 180 pulse. Each cell (or G itself for same waveform
    %    on each side) can be size [npoints, N], where N = 1, 2, or 3.
    % dt: temporal resolution of G [seconds]
    % sep: separation of diffusion gradient lobes (from end of first to
    % start of the other on the other side of 180). [seconds]
    bfact = [];

    if nargin<4
        sep = [];
    end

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
      %if (size(G{1},1) ~= size(G{2},1)) || (length(G) > 2)
      %  error('G improperly defined')
      %end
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
    % if ~isempty(tmp)
    %     minEquivRiseTime = floor(10^6*dt/max(tmp(:))/sqrt(3)); % divide by sqrt(3) for worst case scenario
    %     fprintf('saveBrukerWaveform: Max slew is equivalent to single channel risetime (0 to max G) of %f microseconds\n', minEquivRiseTime);
    %     filename = sprintf('%s_rampTime%d', filename, minEquivRiseTime);
    % end
    
    % Open file and add first line
    fid = fopen( filename, 'w' );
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
    if ~isempty(sep)
        % ##SEPARATION is measured from start of 1st waveform to start of 2nd
        fprintf(fid, '##SEPARATION= %f\n', nG*dt + sep); 
    end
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
