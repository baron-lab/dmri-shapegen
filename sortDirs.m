function dirsOut = sortDirs(dirsIn,dutyFact,thresh)
% Sorts a list of diffusion gradients directions, where dutyFact is a
% measure of the relative gradient duty cycles between directions. The duty
% cycle is distributed throughout the scan to mitigate gradient heating. b0
% images (dutyFact=0) are also distributed.

if nargin<3
    thresh = 0.1;
end

% Distribute the shell with max duty cycle
dirsOut = zeros(size(dirsIn));
inds1 = find(abs(dutyFact - max(dutyFact))<thresh*max(dutyFact));
inds2 = round(linspace(2,size(dirsIn,1),length(inds1)));
inds1 = inds1(randperm(length(inds1))); % Randomize order
dirsOut(inds2,:) = dirsIn(inds1,:);

% Distribute b0
inds1_b0 = find(dutyFact<thresh*max(dutyFact));
inds1_b0 = inds1_b0(randperm(length(inds1_b0))); %Randomize order of b0s from different shapes
inds2_b0 = round(linspace(1,size(dirsIn,1)-1,length(inds1_b0)));

% Find distributed positions for b0 that do not overlap with already
% filled
for n=1:length(inds2_b0)  
    skipped = 0;
    n2 = inds2_b0(n);
    while any(inds2 == n2) 
        n2 = n2+1;
        if n<length(inds2_b0)
            endInd = inds2_b0(n+1);
        else
            endInd = size(dirsIn,1)+1;
        end
        if n2>=endInd
            skipped = 1;
            break;
        end
    end
    if ~skipped
        inds2_b0(n) = n2;
    else
        inds2_b0(n) = -1;
    end
end
inds1_b0 = inds1_b0(inds2_b0>0);
inds2_b0 = inds2_b0(inds2_b0>0);
dirsOut(inds2_b0,:) = dirsIn(inds1_b0,:);

% Randomly fill in the rest of the images
inds1_f = 1:size(dirsOut,1);
inds2_f = 1:size(dirsOut,1);
inds1_f([inds1(:);inds1_b0(:)]) = -1;
inds2_f([inds2(:);inds2_b0(:)]) = -1;
inds1_f = inds1_f(inds1_f>0);
inds2_f = inds2_f(inds2_f>0);
inds1_f = inds1_f(randperm(length(inds1_f)));
dirsOut(inds2_f,:) = dirsIn(inds1_f,:);


end