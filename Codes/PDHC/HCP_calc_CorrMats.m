function HCP_calc_CorrMats(LHfiles,RHfiles,Prefix,outPath)


% LHfiles=g_ls('F:\Works\PDHC_XiXi\Rest1_AICHA\*\*NGR*_L_*100*')
% RHfiles=g_ls('F:\Works\PDHC_XiXi\Rest1_AICHA\*\*NGR*_R_*100*')
% outPath='F:\Works\PDHC_XiXi\TestMat_AICHA_NGR'
% Prefix='AHCHA'


%LRIntra- Corr(LHi,RHi)
%CorrDist-- 1-CorrMat
%CorrMat-- 
%Corr( LL  LR
%      RL  RR)
%EdgeContribut-- ZL*ZR (Finn et al.)
% outPath
if ~exist(outPath,'dir')
mkdir(outPath)
end
%check
n = length(LHfiles);
if n ~= length(RHfiles);
    display('Dimension dont match!')
    return
end
% get the indices of non-zeros edges
tmp1 = triu(struct2array(load(LHfiles{1})));
tmp2 = triu(struct2array(load(RHfiles{1})));

%tmp = triu(ones(size(struct2array(load(LHfiles{1})))));
%Idx = find(tmp~=0);
Idx = find(tmp1~=0 & tmp2~=0 );
% load hemisphere data
for k = 1:n
    LH(k,:) = HCP_Files2TriuVec(LHfiles{k},Idx);
    RH(k,:) = HCP_Files2TriuVec(RHfiles{k},Idx);
end
LRH = [LH;RH];
CorrMat = corrcoef(LRH');
CorrDist = 1-CorrMat;
N = size(CorrMat,1);
LRIntra = diag(CorrMat(1:N/2,N/2+1:end));
% calculate normalized FC measure
m = size(LRH,2);
LHNorm = (LH-repmat(mean(LH,2),1,m))./repmat(std(LH,0,2),1,m);
RHNorm = (RH-repmat(mean(RH,2),1,m))./repmat(std(RH,0,2),1,m);
% edges contribution
EdgeContributionVec = LHNorm.*RHNorm;
  % matrix
for i = 1:n
    t = zeros(size(tmp1,1));
    t(Idx) = EdgeContributionVec(i,:);
    EdgeContributionMat(:,:,i) = t;
end
    save([outPath,filesep,Prefix,'_CorrMats'],'CorrMat','CorrDist','LRIntra','-v7.3');
    save([outPath,filesep,Prefix,'_HemiBrainVecs'],'LH','RH','LHNorm','RHNorm','-v7.3');
    save([outPath,filesep,Prefix,'_EdgeContribution'],'EdgeContributionVec','EdgeContributionMat','-v7.3');
