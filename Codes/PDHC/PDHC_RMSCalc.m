function [RMS_mean,RMS] = PDHC_RMSCalc(txt)
MR = load(txt);
DiffMR = [zeros(1,12);MR(2:end,:)-MR(1:end-1,:)];
RMS = sqrt(sum(DiffMR(:,1:6).^2,2));
RMS_mean = mean(RMS);