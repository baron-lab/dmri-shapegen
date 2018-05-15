function saveGforCamino(fname,G,dt)
% G should have time points in first dim and channels in 2nd dim
% If using OGSE_GradGen to create grads, give output to saveGforCamino via:
%    gradObj = OGSE_GradGen(freq, Nperiods, parameters);
%    saveGforCamino('gradients.scheme', gradObj.G, gradObj.params.dt);

% Open file and add first line
fid = fopen( fname, 'wt' );
fprintf( fid, 'VERSION: GRADIENT_WAVEFORM\n');


% Add all gradients
if iscell(G)
  % Add line for b0
  fprintf( fid, '1 %f 0.0 0.0 0.0\n', size(G{1},1)*dt);
  % Add all others
  for n=1:length(G)
    addline(fid,G{n},dt);
  end
else
  % Add line for b0
  fprintf( fid, '1 %f 0.0 0.0 0.0\n', size(G,1)*dt);
  % Add all others
  addline(fid,G,dt);
end
fclose(fid);

end



function addline(fid,G,dt)
  fprintf( fid, '%d %f ', size(G,1), dt);
  fprintf( fid, '%f %f %f ', G);
  fprintf(fid, '\n');
end
