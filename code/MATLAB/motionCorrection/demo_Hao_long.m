clear
%gcp;

% Get list of data directories
root_dir = 'G:\mp imaging data\imaging\KO\PT\F4899\0816WSLS';
cd 'G:\mp imaging data\imaging\KO\PT\F4899\0816WSLS';
%mkdir image-stitched;
temp = dir('*.tif'); %Edit to specify data directories
data_dirs = {temp.name};
temp = ~(strcmp(data_dirs,'.') | strcmp(data_dirs,'..'));
data_dirs = data_dirs(temp); %remove '.' and '..' from directory list
disp('Directories for movement correction:');
disp(data_dirs');
%savepath = 'X:\HaoWu\matching pennies\2269\1003\image\image-stitched\';

%% load data from the directory

total_Y = [];
tic;
for i= 1:100
    temp_Y = read_file(data_dirs{i});
    %temp_Y = temp_Y(:,:,151:300);
    total_Y = cat(3,total_Y, temp_Y(:,:,:));
end
toc;
saveastiff(total_Y,'total_100.tif'); % save the stitched tiff

total_Y = [];
tic;
for i=101:200
    temp_Y = read_file(data_dirs{i});
    %temp_Y = temp_Y(:,:,151:300);
    total_Y = cat(3,total_Y, temp_Y(:,:,:));
    
end
toc;
saveastiff(total_Y,'total_200.tif'); % save the stitched tiff

total_Y = [];
tic;
for i= 201:300
    temp_Y = read_file(data_dirs{i});
    %temp_Y = temp_Y(:,:,151:300);
    total_Y = cat(3,total_Y, temp_Y(:,:,:));
    
end
toc;
saveastiff(total_Y,'total_300.tif'); % save the stitched tiff
% 
% total_Y = [];
% tic;
% for i= 301:400
%     temp_Y = read_file(data_dirs{i});
%     %temp_Y = temp_Y(:,:,151:300);
%     total_Y = cat(3,total_Y, temp_Y(:,:,:));
%     
% end
% toc;
% 
% saveastiff(total_Y,'total_400.tif'); % save the stitched tiff
% 
% total_Y = [];
% tic;
% for i= 401:500
%     temp_Y = read_file(data_dirs{i});
% %     temp_Y = temp_Y(:,:,151:300);
%     total_Y = cat(3,total_Y, temp_Y(:,:,:));
%     
% end
% toc;
% 
% saveastiff(total_Y,'total_500.tif'); % save the stitched tiff

total_Y2 = [];
tic;
for i= 301:(length(data_dirs)-1)
    temp_Y = read_file(data_dirs{i});
    %temp_Y = temp_Y(:,:,151:300);
    total_Y2 = cat(3,total_Y2, temp_Y(:,:,:));
    
end
toc;

saveastiff(total_Y2,'total_357.tif'); % save the stitched tiff
%% set parameters (first try out rigid motion correction)
% %total_Y = read_file(data_dirs{465});
% options_rigid = NoRMCorreSetParms('d1',size(total_Y,1),'d2',size(total_Y,2),'upd_template',0,'max_shift',30,'us_fac',50,'init_batch',250);
% 
% name1 = 'total_100';
% %M1_name = strcat('corrected_',name1);
% tic; [M1] = normcorre(total_Y,options_rigid); toc %output a corrected tiff for Y1
% saveastiff(M1,append(name1, 'cor.tif'));
% %options_rigid = NoRMCorreSetParms('d1',size(temp_Y,1),'d2',size(temp_Y,2),'upd_template',0,'max_shift',[15,15],'us_fac',20,'init_batch',300);
% 
% %% now try non-rigid motion correction (also in parallel)
% options_nonrigid = NoRMCorreSetParms('d1',size(total_Y,1),'d2',size(total_Y,2),'grid_size',[128,128], ...
%     'mot_uf',4,'max_shift',30,'upd_template',0,'init_batch',500, ...
%     'overlap_pre',32,'us_fac',4);
% tic; %[template2] = normcorre_batch(total_Y,options_nonrigid); toc
% % clear Y;% to save memory
% % options_nonrigid_M3 = NoRMCorreSetParms('d1',size(Y1,1),'d2',size(Y1,2),'grid_size',[32,32],'mot_uf',4,'bin_width',200,'max_shift',15,'max_dev',3,'us_fac',50,'init_batch',200);
% % options_nonrigid_M4 = NoRMCorreSetParms('d1',size(Y2,1),'d2',size(Y2,2),'grid_size',[32,32],'mot_uf',4,'bin_width',200,'max_shift',15,'max_dev',3,'us_fac',50,'init_batch',200);
% tic; [M3] = normcorre(total_Y,options_nonrigid); toc %output a non-rigid for Y1
% % tic; [M4] = normcorre(Y2,options_nonrigid_M4, template2); toc %output a non-rigid for Y2
% 
% %M3&M4: non-rigid
% 
% %% compute metrics
% 
% nnY = quantile(total_Y(:),0.005);
% mmY = quantile(total_Y(:),0.995);
% 
% [cY,mY,vY] = motion_metrics(total_Y,10);%cY: correlation
% [cM1,mM1,vM1] = motion_metrics(M1,10);
% % [cM2,mM2,vM2] = motion_metrics(M2,10);
% T = length(cY);
% % % 
% %% plot metrics
% % figure;
% %     ax1 = subplot(2,3,1); imagesc(mY,[nnY,mmY]);  axis equal; axis tight; axis off; title('mean raw data','fontsize',14,'fontweight','bold')
% %     ax2 = subplot(2,3,2); imagesc(mM1,[nnY,mmY]);  axis equal; axis tight; axis off; title('mean rigid corrected','fontsize',14,'fontweight','bold')
% %     ax3 = subplot(2,3,3); imagesc(mM2,[nnY,mmY]); axis equal; axis tight; axis off; title('mean non-rigid corrected','fontsize',14,'fontweight','bold')
% %     subplot(2,3,4); plot(1:T,cY,1:T,cM1,1:T,cM2); legend('raw data','rigid','non-rigid'); title('correlation coefficients','fontsize',14,'fontweight','bold')
% %     subplot(2,3,5); scatter(cY,cM1); hold on; plot([0.9*min(cY),1.05*max(cM1)],[0.9*min(cY),1.05*max(cM1)],'--r'); axis square;
% %         xlabel('raw data','fontsize',14,'fontweight','bold'); ylabel('rigid corrected','fontsize',14,'fontweight','bold');
% %     subplot(2,3,6); scatter(cM1,cM2); hold on; plot([0.9*min(cY),1.05*max(cM1)],[0.9*min(cY),1.05*max(cM1)],'--r'); axis square;
% %         xlabel('rigid corrected','fontsize',14,'fontweight','bold'); ylabel('non-rigid corrected','fontsize',14,'fontweight','bold');
% %     linkaxes([ax1,ax2,ax3],'xy')
% 
% %% plot shifts        
% 
% % shifts_r = squeeze(cat(3,shifts1(:).shifts));
% % shifts_nr = cat(ndims(shifts2(1).shifts)+1,shifts2(:).shifts);
% % shifts_nr = reshape(shifts_nr,[],ndims(Y)-1,T);
% % shifts_x = squeeze(shifts_nr(:,1,:))';
% % shifts_y = squeeze(shifts_nr(:,2,:))';
% % 
% % patch_id = 1:size(shifts_x,2);
% % str = strtrim(cellstr(int2str(patch_id.')));
% % str = cellfun(@(x) ['patch # ',x],str,'un',0);
% % 
% % figure;
% %     ax1 = subplot(311); plot(1:T,cY,1:T,cM1,1:T,cM2); legend('raw data','rigid','non-rigid'); title('correlation coefficients','fontsize',14,'fontweight','bold')
% %             set(gca,'Xtick',[])
% %     ax2 = subplot(312); plot(shifts_x); hold on; plot(shifts_r(:,1),'--k','linewidth',2); title('displacements along x','fontsize',14,'fontweight','bold')
% %             set(gca,'Xtick',[])
% %     ax3 = subplot(313); plot(shifts_y); hold on; plot(shifts_r(:,2),'--k','linewidth',2); title('displacements along y','fontsize',14,'fontweight','bold')
% %             xlabel('timestep','fontsize',14,'fontweight','bold')
% %     linkaxes([ax1,ax2,ax3],'x')
% 
% %% plot a movie with the results
% % 
% figure;
% for t = 1:1:T
%     subplot(121);imagesc(total_Y(:,:,t),[nnY,mmY]); xlabel('raw data','fontsize',14,'fontweight','bold'); axis equal; axis tight;
%     title(sprintf('Frame %i out of %i',t,T),'fontweight','bold','fontsize',14); colormap('bone')
%     subplot(122);imagesc(M1(:,:,t),[nnY,mmY]); xlabel('non-rigid corrected','fontsize',14,'fontweight','bold'); axis equal; axis tight;
%     title(sprintf('Frame %i out of %i',t,T),'fontweight','bold','fontsize',14); colormap('bone')
%     set(gca,'XTick',[],'YTick',[]);
%     drawnow;
%     pause(0.02);
% end
% 
% %% save rigid file
% % 
% %save(append(name1(1:end-4),'.mat'), 'M1', '-v7.3');
% %options.big = true;
% saveastiff(M1,append(name1, 'cor.tif'));
% saveastiff(total_Y,'total_substack2.tif'); % save the stitched tiff

%% behavior motion correction
%use first ~100 frmaes to motion correct a big file
temp = dir('*.tif'); %Edit to specify data directories
data_dirs = {temp.name};
temp = ~(strcmp(data_dirs,'.') | strcmp(data_dirs,'..'));
data_dirs = data_dirs(temp); %remove '.' and '..' from directory list
disp('Directories for movement correction:');
disp(data_dirs');

%use test to get template
temp_Y = read_file(data_dirs{end-7});
options_rigid = NoRMCorreSetParms('d1',size(temp_Y,1),'d2',size(temp_Y,2),'upd_template',0,'max_shift',30,'us_fac',50,'init_batch',150);
tic; [M0,~,template] = normcorre(temp_Y,options_rigid); toc %output a corrected tiff for Y1
saveastiff(M0,'TEMPLATE.tif');

total_Y = read_file(data_dirs{end-3});
% options_rigid = NoRMCorreSetParms('d1',size(total_Y,1),'d2',size(total_Y,2),'upd_template',0,'max_shift',30,'us_fac',50,'init_batch',150);
name1 = 'total_100';
% M1_name = strcat('corrected_',name1);
tic; [M1,shift] = normcorre(total_Y,options_rigid,template); toc %output a corrected tiff for Y1
saveastiff(M1,append(name1, 'cor.tif'));
clear M1

total_Y = read_file(data_dirs{end-2});
name2 = 'total_200';
% M2_name = strcat('corrected_',name2);                                                                                         
tic; [M1,shift] = normcorre(total_Y,options_rigid,template); toc %output a corrected tiff for Y1
saveastiff(M1,append(name2, 'cor.tif'));
clear M1

total_Y = read_file(data_dirs{end-1});
name2 = 'total_300';
% M2_name = strcat('corrected_',name2);
tic; [M1,shift] = normcorre(total_Y,options_rigid,template); toc %output a corrected tiff for Y1
saveastiff(M1,append(name2, 'cor.tif'));
clear M1
% 
% total_Y = read_file(data_dirs{end-1});
% name2 = 'total_400';
% % M2_name = strcat('corrected_',name2);
% tic; [M1,shift] = normcorre(total_Y,options_rigid,template); toc %output a corrected tiff for Y1
% saveastiff(M1,append(name2, 'cor.tif'));
% clear M1

% total_Y = read_file(data_dirs{end-1});
% name2 = 'total_500';
% % M2_name = strcat('corrected_',name2);
% tic; [M1,shift] = normcorre(total_Y,options_rigid,template); toc %output a corrected tiff for Y1
% saveastiff(M1,append(name2, 'cor.tif'));
% clear total_Y
% 
% total_Y2 = read_file(data_dirs{end});
name2 = 'total_357';
% M2_name = strcat('corrected_',name1);
tic; [M2,shift] = normcorre(total_Y2,options_rigid,template); toc %output a corrected tiff for Y1
ok=6
saveastiff(M2,append(name2, 'cor.tif'));
