Hdr = {'Rest1_aAICHA_GRFCz','Rest1_aAICHA_NGRFCz','Rest1_aBNA_RPI_GRFCz','Rest1_aBNA_RPI_NGRFCz',...
    'Rest2_aAICHA_GRFCz','Rest2_aAICHA_NGRFCz','Rest2_aBNA_RPI_GRFCz','Rest2_aBNA_RPI_NGRFCz'}
%{'MultiTask_AICHA_GRFCz','MultiTask_AICHA_NGRFCz','MultiTask_BNA_GRFCz','MultiTask_BNA_NGRFCz'};
load('/Volumes/GRIZ/PDHC/HCPStats/S1200_GT.mat')

rest1=readtable('/Volumes/GRIZ/PDHC/HCPStats/tableRest1.csv');
rest2=readtable('/Volumes/GRIZ/PDHC/HCPStats/tableRest2.csv');

ID1=S1200Phen.AllID;ID2=rest1.subject_id;[C ia ib]=intersect(ID1,ID2);
for i=1:4
   eval(['S1200Phen.',Hdr{i},'=repmat(NaN,1206,1);']);
    eval(['S1200Phen.',Hdr{i},'(ia)=rest1.',Hdr{i},';']);
end
ID1=S1200Phen.AllID;ID2=rest2.subject_id;[C ia ib]=intersect(ID1,ID2);
for i=5:8
   eval(['S1200Phen.',Hdr{i},'=repmat(NaN,1206,1);']);
    eval(['S1200Phen.',Hdr{i},'(ia)=rest2.',Hdr{i},';']);
end
for i = 1:length(Hdr)
      TwinData = eval(['S1200Phen.',Hdr{i}]);
    % RM single subjects
    MZFam = S1200Phen.AllFAMID(find(S1200Phen.AllMZTwin & (~isnan(TwinData))));
    [C,IA,IC] = unique(MZFam,'stable');  Z=tabulate(IC); MZFID = MZFam(IA(Z(Z(:,2)==2,1)));
    MZID = S1200Phen.AllFAMID((S1200Phen.AllMZTwin & (~isnan(TwinData))));
    MZDatat = TwinData((S1200Phen.AllMZTwin & (~isnan(TwinData))));
    MZSubID = S1200Phen.AllID((S1200Phen.AllMZTwin & (~isnan(TwinData))));
    DZFam = S1200Phen.AllFAMID(find(S1200Phen.AllDZTwin & (~isnan(TwinData))));
    [C,IA,IC] = unique(DZFam,'stable');  Z=tabulate(IC); DZFID = DZFam(IA(Z(Z(:,2)==2,1)));
    DZID = S1200Phen.AllFAMID((S1200Phen.AllDZTwin & (~isnan(TwinData))));
    DZDatat = TwinData((S1200Phen.AllDZTwin & (~isnan(TwinData))));
    DZSubID = S1200Phen.AllID((S1200Phen.AllDZTwin & (~isnan(TwinData))));
    S1200Phen_tmp = S1200Phen( (~isnan(TwinData)),:);
    MZData = []; DZData=[]; MZSubIDnew=[]; DZSubIDnew=[];
    for j = 1:length(MZFID);        idx = find(MZID == MZFID(j));        MZData(j,:) = MZDatat(idx)';        MZSubIDnew(j,:) = MZSubID(idx)';  end    
    for j = 1:length(DZFID);        idx = find(DZID == DZFID(j));        DZData(j,:) = DZDatat(idx)';         DZSubIDnew(j,:) = DZSubID(idx)';     end
   
    MZSubIDnew = MZSubIDnew(:); DZSubIDnew = DZSubIDnew(:);
    N_MZ(i,1) = size(MZSubIDnew,1);     N_DZ(i,1) = size(DZSubIDnew,1);    
    TwinFID = [MZFID;DZFID];TwinSubID = [MZSubIDnew;DZSubIDnew];
    nonTwinFID = setdiff(S1200Phen_tmp.AllFAMID,TwinFID);
    nonTwinSubID = [];
    for j = 1:length(nonTwinFID);    idx = find(S1200Phen_tmp.AllFAMID == nonTwinFID(j));  
        if length(idx)==1, nonTwinSubID(j,:) = S1200Phen_tmp.AllID(idx)';  else nonTwinSubID(j,:) = NaN; end;    end
    N_Singletons(i,1) = sum(~isnan(nonTwinSubID));

    N_total(i,1) =  sum (~isnan(TwinData)) ;
    N_Siblings(i,1) = N_total(i,1) - N_MZ(i,1)  - N_DZ(i,1) -N_Singletons(i,1) ;
    MZICC(i,1) = IPN_icc(MZData,1,'single');
    DZICC(i,1) = IPN_icc(DZData,1,'single');
end
% h2 = 2(ICCMZ-ICCDZ); c2 = 2*ICCDZ-ICCMZ e2 = 1-MZICC;s (Falconer, 1989)
Falconer_h2 = 2.*(MZICC-DZICC); % c2 = 2*DZICC - MZICC; c2(c2<0) = 0; e2 = 1 - h2 - c2; AEe2 = 1-h2;
%(ICCMZ ? ICCDZ) / (1 ? RDZ) (Holzinger1929)
Holzinger_h2 = (MZICC-DZICC)./(1-DZICC);

Heritability = table(MZICC,DZICC,Falconer_h2,Holzinger_h2,'RowNames',Hdr);


writetable(Heritability,'/Volumes/GRIZ/PDHC/HCPStats/HeritabilitySummaryICC250102.csv')

save('HeritabilitySummaryICC.mat','Heritability')
bar([MZICC([1:4,9:end],:) DZICC([1:4,9:end],:)],'DisplayName','Twins')
xlabel('Zygosity','FontSize',12,'Interpreter','none');
set(gca,'xtick',[1:size(MZICC([1:4,9:end],:),1)]);
set(gca, 'xticklabel',strrep(strrep(Hdr(1,[1:4,9:end]),'_',' '),'FCz',''));
ylabel('ICC(1,1)','FontSize',12,'Interpreter','none');%纵坐标字体大小为12
set(gca,'FontSize',12);%整个图字体大小为12
set(gca,'XTickLabelRotation',15)
legend('MZ','DZ','location','NorthWest','orientation','horizontal');
saveas(gcf,'HeritabilitySummaryICC.jpg');
