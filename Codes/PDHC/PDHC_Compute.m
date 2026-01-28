
function [PDHC,IPSI, CONT,LL, RR, LR] = PDHC_Compute(MAT)
%R1 = load('D:\Sync\Project\PDHC\Data\HCP\CorrMats\aREST1_AICHA_GRFCz_CorrMats.mat')
R1 = load(MAT);
R1.Dist = 1-R1.LRIntra;     N = length(R1.Dist);
R1.LL = R1.CorrDist(1:N,1:N);   R1.RR = R1.CorrDist(N+1:end,N+1:end);   
R1.LR = R1.CorrDist(1:N,N+1:end);   R1.RL = R1.CorrDist(N+1:end,1:N);
R1.LL = R1.LL - diag(diag(R1.LL));    R1.RR = R1.RR - diag(diag(R1.RR));
R1.LR = R1.LR - diag(diag(R1.LR));   R1.RL = R1.RL - diag(diag(R1.RL));

    LL = triu(R1.LL); LL = LL(LL~=0);
    LR = R1.LR(R1.LR~=0); %RL = R1.RL(R1.RL~=0);%LR=RL
    RR = triu(R1.RR); RR = RR(RR~=0);
    PDHC = R1.Dist;
    IPSI=[LL,RR];
    CONT=LR;
end