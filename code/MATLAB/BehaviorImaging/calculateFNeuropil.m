function [dFFNeuropil, neuropilMask] = calculateFNeuropil(tiffs, ROI, radii, cellf)
%CALCULATEDFFNEUROPIL TODO: Summary of this function goes here
%   TODO: Detailed explanation goes here
%   ROI is a logical array of the same size as tiff. The one's in it
%   indicates the location of ROI.
% DEBUG=1;
NTiff = size(tiffs, 3);% number of frames
dimTiff = size(tiffs, 1); % number of dimension (512 x 512)
%maskedImgs = zeros(size(tiffs));
assert(dimTiff == size(tiffs, 2));

nhood1 = ones(2*radii(1)+1);% inner circle 
nhood2 = ones(2*radii(2)+1);% outer circle

dilated_bw1 = imdilate(ROI, nhood1);% apply inner circle to ROI
dilated_bw2 = imdilate(ROI, nhood2);% apply outer circle to ROI
neuropilMask = xor(dilated_bw2, dilated_bw1);
%neuropilMask = repmat(neuropilMask, [1, 1, NTiff]);% turn to 3-dimension
%maskedImgs(neuropilMask) = tiffs(neuropilMask);
% dFFNeuropil = mean(tiffs(temp_mask), [1,2]);
for f = 1:NTiff
    tt = tiffs(:,:,f);
    dFFNeuropil(f) = mean(tt(neuropilMask), 'all');
end

end