%% WorkFlow
% 12/10/2018 xixi update for newly processed data ( remove block design and fixation)

%% Step1.1 Sort Txt Data 
clear
InPath ='/mnt/data5/zhaochenxi/Data/HCP_fMRI/20190118new/';
OutPath = 'cd';
% 
%Prefix = {'EMOTION','MOTOR','LANGUAGE','WM'};
%cellfun(@(x) DHFC_prepData(InPath,OutPath,x),Prefix);
% 01/20/2019
Prefix = {'EMOTION','MOTOR','LANGUAGE','WM','GAMBLING','SOCIAL','RELATIONAL'}

parfor i = 1:length(Prefix)
cellfun(@(x) DHFC_prepData(InPath,OutPath,x),Prefix(i));
end
Prefix = {'REST1','REST2','MultiTask'}

parfor i = 1:length(Prefix)
cellfun(@(x) DHFC_prepData(InPath,OutPath,x),Prefix(i));
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%5


%% Step1.2 Quality Control
Path = '/mnt/data6/HCP_fMRI/HCP_FC/';
cd(Path)
QCA = [105620 110613 111312 112112 114924 122418 122620 124422 134627 134829 139637 140117 145127 146836 147737 148840 150019 156435 163432 166438 168139 177140 178849 180836 181131 190132 195849 199655 200210 201515 224022 270332 360030 433839 461743 518746 522434 552544 628248 656657 709551 734045 767464 943862 958976 970764 994273];
for i = 1:length(QCA)
    [s,o]= system(['rm -rf ',Path,filesep,num2str(QCA(i))])
end

% RM for Task's folder Tasks are done.
Prefix = {'EMOTION','MOTOR','LANGUAGE','WM','GAMBLING','SOCIAL','RELATIONAL','MultiTask'}

QCC = [134627 136126 136631 138130 145632 146129 165941 176744 177241 186040 204218 221218 238033 257946 299760 392750 393550 413934 468050 555954 567759 590047 763557 765864 783462 815247 818455 818859 825553 902242 943862 962058 970764]
for j = 1:length(Prefix)
    for i = 1:length(QCC)
        %[s,o]= system(['ls  ',Path,filesep,num2str(QCC(i))])
        [s,o]= system(['rm -rf ',Path,filesep,num2str(QCC(i)),'/a',Prefix{j},'_*'])
    end
end


%% Step2 Get ID
opath = '/mnt/data6/HCP_fMRI/HCP_FC/';
Modal = {'REST1','REST2','EMOTION','MOTOR','LANGUAGE','WM','GAMBLING','SOCIAL','RELATIONAL','MultiTask'};
% Pre = Modal{i};
for i = 1:length(Modal)
    Pre = Modal{i};
    tmp = g_ls([opath,filesep,'*',filesep,'a',Pre,'_AICHA_GRFCz_L_*.mat']);
    ID{i,1} = str2num(cell2mat(cellfun(@(x) x{6},...
    cellfun(@(x) regexp(x,'/','split'),tmp,'UniformOutput',0),'UniformOutput',0)));
end
save('/mnt/data6/HCP_fMRI/ID.mat','ID','Modal')

%% Step2 Calculate correlation mats
clear
% This script  aims to calculate the Correlation Mats for each Modality
% Modality = {'Rest1','Rest2','EMOTION','MOTOR','LANGUAGE','WM'};
% Modality = {'GAMBLING','RELATIONAL','SOCIAL'};
% Modality = {'HCP_MultiFC'};
Modality = {'REST1','REST2','MultiTask'};

AtlasGR = {'AICHA_NGRFCz','AICHA_GRFCz','BNA_NGRFCz','BNA_GRFCz'};
Path = '/mnt/data1/zhaochenxi/HCP_DHFC/HCP/';
OPath = [Path,filesep,'CorrMats'];
for i = 1:length(Modality)
    for j = 1:4
    Prefix{i,j} = ['a',Modality{i},'_',AtlasGR{j}];
    end
end
Prefix = Prefix(:);
parfor i = 1:length( Prefix)
    LHfiles  =  g_ls(['/mnt/data6/HCP_fMRI/HCP_FC/*/',Prefix{i},'_L_*.mat']);
    % RHfiles  =  g_ls([Path,'/*/',Prefix,'_R_*.mat']);
    RHfiles = cellfun(@(x) strrep(x,'_L_','_R_'), LHfiles,'UniformOutput',0);
    HCP_calc_CorrMats(LHfiles,RHfiles,Prefix{i},OPath);
end


%% Step4 Heritablity computation
% generate pedigree and phenotype files
clear
FCPath = '/mnt/data6/HCP_fMRI/HCP_FC/';
OutPath = '/mnt/data1/zhaochenxi/HCP_DHFC/HCP/';
mkdir([OutPath,'/Heritability/']);
cd([OutPath,'/Heritability/']);

% Modality = {'EMOTION','MOTOR','LANGUAGE','WM'};
% Modality = {'GAMBLING','SOCIAL','RELATIONAL','HCP_MultiFC'};
Modality = {'REST1','REST2','EMOTION','MOTOR','LANGUAGE','WM','GAMBLING','SOCIAL','RELATIONAL','MultiTask'};
paths=fileparts(which('ZCX_S1200Pedigree.m'));
copyfile([paths,'/pheno_analysis.tcl'],[OutPath,'/Heritability/']);
Corrpath ='/mnt/data1/zhaochenxi/HCP_DHFC/HCP/CorrMats/'
for i = 1:length(Modality)
    IDt = regexp(g_ls([FCPath,'/*/a',Modality{i},'_BNA_GR*_L_*.mat']),'/HCP_FC/(.*)/a','tokens');
    ID{i} = cellfun(@(x) str2num(x{1}{1}),IDt);
    OutputPedi = [OutPath,'/Heritability/',Modality{i},'_Pedigree.csv'];
    ZCX_S1200Pedigree(ID{i},OutputPedi);
    OutputPheno = [OutPath,'/Heritability/',Modality{i},'_Phenotype.csv'];
    ZCX_S1200Phenotype(ID{i},Modality{i},OutputPheno,Corrpath);
    % run solar
    ZCX_Solar(OutputPedi,OutputPheno);
end

% write out h2 results
Dir = [OutPath,'/Heritability/'];
[Left,Data]=ZCX_readPolygen(Dir,'HeritabilitySummary');
Hdr = {'H2','p','SE'};
save([OutPath,'/Heritability/HeritabilitySummary.mat'],'Data','Left','Hdr');
%% Step5.1.1 Heritablity computation with no covariates
% generate pedigree and phenotype files
clear
FCPath = '/mnt/data6/HCP_fMRI/HCP_FC/';
OutPath = '/mnt/data1/zhaochenxi/HCP_DHFC/HCP/';
mkdir('/mnt/data1/zhaochenxi/HCP_DHFC/HCP/HeritabilityNoCov/')
cd('/mnt/data1/zhaochenxi/HCP_DHFC/HCP/HeritabilityNoCov/')
Modality = {'REST1','REST2','EMOTION','MOTOR','LANGUAGE','WM','GAMBLING','SOCIAL','RELATIONAL','MultiTask'};
paths=fileparts(which('ZCX_S1200Pedigree.m'));
copyfile([paths,'/pheno_analysis_nocov.tcl'],[OutPath,'/HeritabilityNoCov/']);
Corrpath ='/mnt/data1/zhaochenxi/HCP_DHFC/HCP/CorrMats/'
for i = 1
    IDt = regexp(g_ls([FCPath,'/*/a',Modality{i},'_BNA_GR*_L_*.mat']),'/HCP_FC/(.*)/a','tokens');
    ID{i} = cellfun(@(x) str2num(x{1}{1}),IDt);
    OutputPedi = [OutPath,'/HeritabilityNoCov/',Modality{i},'_Pedigree.csv'];
    ZCX_S1200Pedigree(ID{i},OutputPedi);
    OutputPheno = [OutPath,'/HeritabilityNoCov/',Modality{i},'_Phenotype.csv'];
    ZCX_S1200Phenotype(ID{i},Modality{i},OutputPheno,Corrpath);
    % run solar
    ZCX_SolarNoCov(OutputPedi,OutputPheno);
end
% write out h2 results
Dir = [OutPath,'/HeritabilityNoCov/'];
cd(Dir);
[Left,Data]=ZCX_readPolygen(Dir,'HeritabilitySummary');
Hdr = {'H2','p','SE'};
save([Dir,'/HeritabilitySummary.mat'],'Data','Left','Hdr');

%% Step6.1 SubNetwork
% Prepare for Subnets
HCP_AICHA_SubNets_Pre('/mnt/data1/zhaochenxi/HCP_DHFC/HCP/SubNets')
HCP_BNA_SubNets_Pre('/mnt/data1/zhaochenxi/HCP_DHFC/HCP/SubNets')
% Calculate correlation 
clear
rootpath = '/mnt/data1/zhaochenxi/HCP_DHFC/HCP/';
Modality = {'REST1','REST2','EMOTION','MOTOR','LANGUAGE','WM','GAMBLING','SOCIAL','RELATIONAL','MultiTask'};
AtlasGR = {'AICHA_NGRFCz','AICHA_GRFCz','BNA_NGRFCz','BNA_GRFCz'};
for i = 1:length(Modality)
    for j = 1:4
    Prefix = ['a',Modality{i},'_',AtlasGR{j}];
    HCP_calc_CorrMats_SubNets(rootpath,Prefix);
    end
end

%% Step7.1 Identification for R coefficient
clear
Modality = {'REST1','REST2','EMOTION','MOTOR','LANGUAGE','WM','GAMBLING','SOCIAL','RELATIONAL','MultiTask'};
AtlasGR = {'AICHA_NGRFCz','AICHA_GRFCz','BNA_NGRFCz','BNA_GRFCz'};
for i = 1:length(Modality)
    for j = 1:4
        Prefix{i,j} = ['a',Modality{i},'_',AtlasGR{j}];
    end
end
Prefix = Prefix(:);
CorrMatPath ='/mnt/data1/zhaochenxi/HCP_DHFC/HCP/CorrMats/';
oPath='/mnt/data1/zhaochenxi/HCP_DHFC/HCP/';
mkdir([oPath,'/Identification/'])
cd([oPath,'/Identification/'])
for i = 1:length(Prefix)
    [IdetData(i,1),IdetData(i,2),IdetData(i,3),IdetData(i,4)]=HCP_Hemi_Indent(CorrMatPath,Prefix{i},[oPath,'/Identification/']);
end
%L_R_CorrNum,L_R_Indentification,R_L_CorrNum,R_L_Indentification
IdentHdr = {'L_R_CorrectNumber','L_R_IdentificationRate',...
    'R_L_CorrectNumber','R_L_IdentificationRate'};
t = table((IdetData(:,1)),(IdetData(:,2)),(IdetData(:,3)),(IdetData(:,4)),'VariableNames',IdentHdr,'RowNames',Prefix');
writetable(t,[oPath,'/Identificationn/IdentificationSummary.csv'],'WriteRowNames',1);
save([oPath,'/Identification/IdentificationSummary.mat'],'t');

% Significance for identification
clear
Modality = {'REST1','REST2','EMOTION','MOTOR','LANGUAGE','WM','GAMBLING','SOCIAL','RELATIONAL','MultiTask'};
AtlasGR = {'AICHA_NGRFCz','AICHA_GRFCz','BNA_NGRFCz','BNA_GRFCz'};
for i = 1:length(Modality)
    for j = 1:4
        Prefix{i,j} = ['a',Modality{i},'_',AtlasGR{j}];
    end
end
Prefix = Prefix(:);
CorrMatPath ='/mnt/data1/zhaochenxi/HCP_DHFC/HCP/CorrMats/';
oPath='/mnt/data1/zhaochenxi/HCP_DHFC/HCP/Identification/';
cd([oPath])
Pipeline_opt=ZCX_pipeInit('qsub','-q short -l nodes=1:ppn=4',40,[oPath,'/PremutationLogs'])
for i = 1:length(Prefix)
    JobName1 = ['gr_' num2str(i)];
    Pipeline.(JobName1).command = 'HCP_Hemi_Indent_Sig(opt.CorrMatPath,opt.Prefix,opt.oPath,1000)';
    Pipeline.(JobName1).opt.CorrMatPath = CorrMatPath;
    Pipeline.(JobName1).opt.Prefix = Prefix{i};
    Pipeline.(JobName1).opt.oPath = oPath;    
end
psom_run_pipeline(Pipeline,Pipeline_opt);
