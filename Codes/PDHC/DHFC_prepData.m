function DHFC_prepData(InPath,OutPath,Prefix)
%% rest1 AICHA BNA GR_FC_Z NGR_FC_Z
% Prefix='BNA_RPI';
% InPath='F:\Works\PDHC_XiXi\rest1';
% OutPath='F:\Works\PDHC_XiXi\Rest1_OrgMat'

GR_FC_Z = g_ls([InPath,filesep,'LR',filesep,'GR_scrub',filesep,Prefix,filesep,'FC_Z',filesep,'*.txt']);
NGR_FC_Z = g_ls([InPath,filesep,'LR',filesep,'NGR_scrub',filesep,Prefix,filesep,'FC_Z',filesep,'*.txt']);

IDtemp = cellfun(@(x) regexp(x,'z(.*).txt','tokens'),GR_FC_Z,'UniformOutput',0);

% Phase = cellfun(@(x) regexp(x,[Prefix,'/(.*)/FC_Z'],'tokens'),g_ls([paths,'/zbcWGS*.txt']),'UniformOutput',0);
cellfun(@(x) mkdir(cat(2,OutPath,filesep,x{1}{1})),IDtemp)
Phase = 'LR';
GR_FC_Z_base= cellfun(@(x) cat(2,OutPath,filesep,x{1}{1},filesep,'a',Prefix,'_GRFCz_',x{1}{1}),IDtemp,'UniformOutput',0);
NGR_FC_Z_base = cellfun(@(x) cat(2,OutPath,filesep,x{1}{1},filesep,'a',Prefix,'_NGRFCz_',x{1}{1}),IDtemp,'UniformOutput',0);

cellfun(@(txt,mat)  DHFC_AveHemiMat(txt,mat),GR_FC_Z,GR_FC_Z_base);
cellfun(@(txt,mat)  DHFC_AveHemiMat(txt,mat),NGR_FC_Z,NGR_FC_Z_base);

% %average
% cellfun(@(txt,mat)  DHFC_avePhase(txt,mat),GR_FC_Z,GR_FC_Z_base);
% %hemi
% cellfun(@(txt,mat)  DHFC_HemiMat(txt,mat),GR_FC_Z_base,GR_FC_Z_base);

function DHFC_AveHemiMat(GR_FC_Z,GR_FC_Z_base)
D = DHFC_avePhase(GR_FC_Z,GR_FC_Z_base);
if D
DHFC_HemiMat(GR_FC_Z_base,GR_FC_Z_base);
end


function DHFC_HemiMat(in,out)
if strcmp(in(end-3:end),'.mat')
    a = struct2array(load(in));
elseif strcmp(in(end-3:end),'.txt')
    a = load(in);
else
    a = struct2array(load([in,'.mat']));
end
    n = size(a,1);
    FCMat_L = a(1:2:n,1:2:n);
    FCMat_R = a(2:2:n,2:2:n);
    outL = strrep(out,'GRFCz_','GRFCz_L_');
    outR = strrep(out,'GRFCz_','GRFCz_R_');
    save(outL,'FCMat_L')
    save(outR,'FCMat_R')