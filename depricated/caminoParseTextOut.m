function [sigvals,freevals] = caminoParseTextOut(txtOrFilename)
    % Parse command line output of camino datasynth command. Can supply a
    % filename that it was saved to or a string containing the text
    % e.g. 
    % [status, txtout] = system(commandContainingDatasynth); 
    % [sigvals,freevals] = caminoParseTextOut(txtout);
    
    if nargin<1
        txtOrFilename = 'invivo_uFA_spherical_empty_D03_0.out';
    end

    if exist(txtOrFilename,'file')
        txt = fileread(txtOrFilename);
    else
        txt = txtOrFilename;
    end
    
    % Extract all signal outputs
    sigvals = parseForKey(txt,'signal = ');
    freevals = parseForKey(txt,'free = ');

end

function out = parseForKey(txt,key)
    k = strfind(txt, key);
    out = zeros(length(k),1);
    for n=1:length(k)
        substr = txt(k(n)+length(key) : end);
        out(n) = sscanf(substr(1:end), '%g', 1);
    end
end