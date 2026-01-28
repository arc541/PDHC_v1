% PDHC stats
%2024-04-16
addpath(genpath('F:\Works\PDHC_XiXi\Griz_CodeFromXX'))
%call HCP_calc_CorrMats(LHfiles,RHfiles,Prefix,outPath)
%% calculate the correlation R between LH-RH,LH-LH,RH-RH
atlas_name={'BNA','AICHA'};
rest_name={'Rest1','Rest2'};
Regre={'GRFCz','NGRFCz'}
FC_path='F:\Works\PDHC_XiXi\FC_Mat\HCP';
for i=1:2
    for j=1:2
        for k=1:2
            clear IDx Pref
            GR_dir_LH=g_ls(strcat(FC_path,filesep,rest_name{i},'_',atlas_name{j},filesep,'*',filesep,'*_',Regre{k},'_L*.mat'));
            [dirName,t]=fileparts(GR_dir_LH{1}); Pref=regexp(t,'(.*)_L_','tokens');Pref=Pref{1}{1};
            IDx=cellfun(@(x) regexp(x,'_L_(.*).mat','tokens'),GR_dir_LH);
            GR_dir_RH=cellfun(@(x) strcat(dirName(1:end-7),filesep,x,filesep,Pref,'_R_',x,'.mat'),IDx);
            HCP_calc_CorrMats(GR_dir_LH,GR_dir_RH,strcat(rest_name{i},'_',Pref),'F:\Works\PDHC_XiXi\FC_Mat\HCP\CorrMats');
        end
    end
end

%% compute PDHC
ResultFolder='F:\Works\PDHC_XiXi\FC_Mat\HCP\CorrMats'
MatsList=g_ls([ResultFolder,'\*CorrMats.mat'])
dataR={'Rest1','Rest2'}
for i=1:length(MatsList)
    [~,fileName]=fileparts(MatsList{i});
    fileName=regexp(fileName,'(.*)_CorrMats','tokens');fileName=fileName{1}{1};
    [PDHC,IPSI, CONT] = PDHC_Compute(MatsList{i});
    eval(['TablePDHC.',fileName,'=PDHC;'])
end
load('F:\Works\PDHC_XiXi\FC_Mat\HCP\HCP_Demo_Cog.mat')
tableRest1=HCPDatasetREST1;
tableRest2=table;
tableRest2.subject_id=HCPDatasetREST2.subject_id;

tableRest1.Rest1_aAICHA_GRFCz=TablePDHC.Rest1_aAICHA_GRFCz;
tableRest1.Rest1_aAICHA_NGRFCz=TablePDHC.Rest1_aAICHA_NGRFCz;
tableRest1.Rest1_aBNA_RPI_GRFCz=TablePDHC.Rest1_aBNA_RPI_GRFCz;
tableRest1.Rest1_aBNA_RPI_NGRFCz=TablePDHC.Rest1_aBNA_RPI_NGRFCz;
tableRest2.Rest2_aAICHA_GRFCz=TablePDHC.Rest2_aAICHA_GRFCz;
tableRest2.Rest2_aAICHA_NGRFCz=TablePDHC.Rest2_aAICHA_NGRFCz;
tableRest2.Rest2_aBNA_RPI_GRFCz=TablePDHC.Rest2_aBNA_RPI_GRFCz;
tableRest2.Rest2_aBNA_RPI_NGRFCz=TablePDHC.Rest2_aBNA_RPI_NGRFCz;
tableRest1Rest2=innerjoin(tableRest1,tableRest2,'LeftKeys','subject_id','RightKeys','subject_id');
writetable(tableRest1,'F:\Works\PDHC_XiXi\FC_Mat\HCP\tableRest1.csv','Delimiter',',')
writetable(tableRest2,'F:\Works\PDHC_XiXi\FC_Mat\HCP\tableRest2.csv','Delimiter',',')
writetable(tableRest1Rest2,'F:\Works\PDHC_XiXi\FC_Mat\HCP\tableRest1Rest2.csv','Delimiter',',')

%% ks test
table1=readtable('F:\Works\PDHC_XiXi\FC_Mat\HCP\tableRest1Rest2.csv');
ks_table=table;

[~, ks_table.AICHA_GRFC(1,1) ks_table.AICHA_GRFC(2,1)]=kstest2(table1.Rest1_aAICHA_GRFCz,table1.Rest2_aAICHA_GRFCz);
[~, ks_table.AICHA_NGRFCz(1,1) ks_table.AICHA_NGRFCz(2,1)]=kstest2(table1.Rest1_aAICHA_NGRFCz,table1.Rest2_aAICHA_NGRFCz);
[~, ks_table.BNA_RPI_GRFCz(1,1) ks_table.BNA_RPI_GRFCz(2,1)]=kstest2(table1.Rest1_aBNA_RPI_GRFCz,table1.Rest2_aBNA_RPI_GRFCz);
[~,  ks_table.BNA_RPI_NGRFCz(1,1) ks_table.BNA_RPI_NGRFCz(2,1)]=kstest2(table1.Rest1_aBNA_RPI_NGRFCz,table1.Rest2_aBNA_RPI_NGRFCz);
[~, ks_table.Rest1_GRFCz(1,1) ks_table.Rest1_GRFCz(2,1)]=kstest2(table1.Rest1_aAICHA_GRFCz,table1.Rest1_aBNA_RPI_GRFCz);
[~, ks_table.Rest1_NGRFCz(1,1) ks_table.Rest1_NGRFCz(2,1)]=kstest2(table1.Rest1_aAICHA_NGRFCz,table1.Rest1_aBNA_RPI_NGRFCz);
[~, ks_table.Rest2_GRFCz(1,1) ks_table.Rest2_GRFCz(2,1)]=kstest2(table1.Rest2_aAICHA_GRFCz,table1.Rest2_aBNA_RPI_GRFCz);
[~, ks_table.Rest2_NGRFCz(1,1) ks_table.Rest2_NGRFCz(2,1)]=kstest2(table1.Rest2_aAICHA_NGRFCz,table1.Rest2_aBNA_RPI_NGRFCz);
n1=size(table1,1)
names=ks_table.Properties.VariableNames;
for i=1:8
    eval(['ks_table.',names{i},'(3) = ks_table.',names{i},'(2) * sqrt((n1 * n1) / (n1 + n1))']);
end
ks_table.Properties.RowNames=[{'P'},{'KS'},{'Z'}];
%% ICC
table1=readtable('/Volumes/GRIZ/PDHC/HCPStats/tableRest1Rest2.csv');
%IPN_icc(Test_Retest.AICHA_GSR,1,'single')

icc(1,1)=IPN_icc([table1.Rest1_aAICHA_GRFCz,table1.Rest2_aAICHA_GRFCz],1,'single');
icc(1,2)=IPN_icc([table1.Rest1_aBNA_RPI_GRFCz,table1.Rest2_aBNA_RPI_GRFCz],1,'single');

icc(1,3)=IPN_icc([table1.Rest1_aAICHA_GRFCz,table1.Rest1_aBNA_RPI_GRFCz],1,'single');
icc(1,4)=IPN_icc([table1.Rest2_aAICHA_GRFCz,table1.Rest2_aBNA_RPI_GRFCz],1,'single');


icc(1,1)=IPN_icc([table1.Rest1_aAICHA_NGRFCz,table1.Rest2_aAICHA_NGRFCz],1,'single');
icc(1,2)=IPN_icc([table1.Rest1_aBNA_RPI_NGRFCz,table1.Rest2_aBNA_RPI_NGRFCz],1,'single');

icc(1,3)=IPN_icc([table1.Rest1_aAICHA_NGRFCz,table1.Rest1_aBNA_RPI_NGRFCz],1,'single');
icc(1,4)=IPN_icc([table1.Rest2_aAICHA_NGRFCz,table1.Rest2_aBNA_RPI_NGRFCz],1,'single');
%% Corr

[r p]=corrcoef([table1.Rest1_aAICHA_GRFCz,table1.Rest2_aAICHA_GRFCz,table1.Rest1_aBNA_RPI_GRFCz,table1.Rest2_aBNA_RPI_GRFCz])
[r p]=corrcoef([table1.Rest1_aAICHA_NGRFCz,table1.Rest2_aAICHA_NGRFCz,table1.Rest1_aBNA_RPI_NGRFCz,table1.Rest2_aBNA_RPI_NGRFCz])

%% Recong



CorrMatsPath='/Volumes/GRIZ/PDHC/HCP/CorrMats/';
atlas_name={'aBNA_RPI','aAICHA'};
rest_name={'Rest1','Rest2'};
Regre={'GRFCz','NGRFCz'}
oPath='/Volumes/GRIZ/PDHC/HCPStats/0PDHC_Idenfication/'
mkdir(oPath)
for i=1:2
    for j=1:2
        for k=1:2
            Prefix=strcat(rest_name{i},'_',atlas_name{j},'_',Regre{k});
           % [L_R_CorrNum,L_R_Indentification,R_L_CorrNum,R_L_Indentification]=HCP_Hemi_Indent(CorrMatsPath,Prefix,oPath);
                    [L_R_Indentification,L_R_IndentificationP,R_L_Indentification,R_L_IndentificationP]=HCP_Hemi_Indent_Sig(CorrMatsPath,Prefix,oPath,1000);

        end
    end
end

HemiBrainVecs='/Volumes/GRIZ/PDHC/HCP/CorrMats/'
oPath='/Volumes/GRIZ/PDHC/HCPStats/0PDHC_Idenfication/'
atlas_name={'aBNA_RPI','aAICHA'};
Regre={'GRFCz','NGRFCz'}
for i=1:2
    for j=1:2    
Prefix=strcat(atlas_name{i},'_',Regre{j});
Prefix1=strcat('Rest1_',Prefix);Prefix2=strcat('Rest2_',Prefix);

%[L_R_CorrNum,L_R_Indentification,R_L_CorrNum,R_L_Indentification,Mean_Indentification]=HCP_Hemi_Indent_Bet(HemiBrainVecs,Prefix,Prefix1,Prefix2,'REST1','REST2',oPath)
  [L_R_Indentification,L_R_IndentificationP,R_L_Indentification,R_L_IndentificationP]=HCP_Hemi_Indent_Sig_bet(HemiBrainVecs,Prefix,Prefix1,Prefix2,'REST1','REST2',oPath,1000)
 
    end
    end
