function varargout = cellROI_dendrites(varargin)
%To edit/open this program, use "File --> New --> GUI"

% Begin initialization code - DO NOT EDIT
gui_Singleton = 1;
gui_State = struct('gui_Name',       mfilename, ...
                   'gui_Singleton',  gui_Singleton, ...
                   'gui_OpeningFcn', @cellselect_OpeningFcn, ...
                   'gui_OutputFcn',  @cellselect_OutputFcn, ...
                   'gui_LayoutFcn',  [] , ...
                   'gui_Callback',   []);
if nargin && ischar(varargin{1})
    gui_State.gui_Callback = str2func(varargin{1});
end

if nargout
    [varargout{1:nargout}] = gui_mainfcn(gui_State, varargin{:});
else
    gui_mainfcn(gui_State, varargin{:});
end
% End initialization code - DO NOT EDIT


% --- Executes just before cellselect is made visible.
function cellselect_OpeningFcn(hObject, eventdata, handles, varargin)
% This function has no output args, see OutputFcn.
% hObject    handle to figure
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
% varargin   command line arguments to cellselect (see VARARGIN)

% Choose default command line output for cellselect
clear global;
handles.output = hObject;

% Update handles structure
guidata(hObject, handles);

% UIWAIT makes cellselect wait for user response (see UIRESUME)
% uiwait(handles.figure1);



% --- Outputs from this function are returned to the command line.
function varargout = cellselect_OutputFcn(hObject, eventdata, handles) 
% varargout  cell array for returning output args (see VARARGOUT);
% hObject    handle to figure
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

% Get default command line output from handles structure
varargout{1} = handles.output;


% --- Executes on button press in loadimagestack.
function pushbutton_loadimagestack_Callback(hObject, eventdata, handles)
% hObject    handle to loadimagestack (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

global pic meanproj_pic savedroi_pic
global var_pic bw cellmask
global xcorrpic
global nX nY nZ
global cellf
global cellx celly
global pathname
global varWhiteLev zprojWhiteLev

cellx=zeros(15);    %x,y coordinates for the current roi
celly=zeros(15);
cellf=[];           %time-lapse fluorescence for the current roi

%cd('C:\Users\KWANLAB\Desktop\Image Analysis');
% cd('/Users/alexkwan/Desktop/Data/GUI');
[filename, pathname] = uigetfile('*.tif', 'Pick a TIF file');
cd(pathname);
disp(['loading ' pathname filename '...'])
%if using scanimage routine
%[header, picall]=scim_openTif(strcat(pathname,filename));
%pic=squeeze(picall(:,:,2,:));
%xcorrpic=uint16(zeros(size(pic))); 
%clear picall;

%if loading turboreg images
pic=loadtiffseq(pathname,filename);

%for resonant scanner scanimage
pic=pic+min(min(min(pic)));
pic=uint16(pic+abs(min(pic(:))));

[nY nX nZ]=size(pic)
savedroi_pic=false(nY,nX);  %mask of all the saved roi
bw=false(nY,nX);            %mask of the currently selected roi
mkdir(['ROI_' filename]);
cd(['ROI_' filename]);
if (isunix)   %it is a Mac/Unix
    pathname=[pwd '/'];
else    %it is a PC
    pathname=[pwd '\'];
end
set(handles.edit8,'String',filename(1:end-4));

set(handles.text1,'String',[num2str(nZ) ' frames of ' num2str(nX) 'x' num2str(nY) ' loaded.']);

zprojWhiteLev=str2num(get(handles.edit11,'String'));
cla(handles.axes1);
graymap=[linspace(0,1,253) 1 1; linspace(0,1,253) 1 0; linspace(0,1,253) 0 0]';
% meanproj_pic=mean(double(pic(:,:,1:1:end)),3); %for long sessions, 3x downsample
meanproj_pic=max(double(pic(:,:,1:100:end)),[],3); %for long sessions, 3x downsample
temp_pic=round(zprojWhiteLev*253)*meanproj_pic/max(max(meanproj_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
temp_pic(temp_pic>252)=252;
colormap(handles.axes1,graymap);
image(temp_pic,'Parent',handles.axes1);
axis(handles.axes1, 'off', 'equal');

varWhiteLev=str2num(get(handles.edit10,'String'));
cla(handles.axes4);
disp('Getting variance projection...')
var_pic=max(double(pic(:,:,1:100:end)),[],3); %MAX PROJECTION
% var_pic=var(double(pic(:,:,1:10:end)),[],3); %VAR PROJECTION

temp_pic=uint16(round(varWhiteLev*253)*var_pic/max(max(var_pic)));
temp_pic(temp_pic>252)=252;
image(temp_pic,'Parent',handles.axes4);
axis(handles.axes4, 'off', 'equal');

% --- Executes on button press in pushbutton_selectcellpoly.
function pushbutton_selectcellpoly_Callback(hObject, eventdata, handles)
% hObject    handle to pushbutton_selectcellpoly (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

global pic meanproj_pic savedroi_pic
global var_pic bw cellmask
global xcorrpic
global nX nY nZ
global cellf
global cellx celly
global pathname
global varWhiteLev zprojWhiteLev
global ovrly_pic ovrlyWhiteLev ovrlyFrameState  
global selectAxis
global picFrame
global loadFrame


cellx=zeros(15);
celly=zeros(15);
dff=zeros(nZ,1);

if selectAxis==1
    axes(handles.axes4);
else
    axes(handles.axes1);
end

[bw,xi,yi] = roipoly;

size(bw);

cellx=[xi; xi(size(xi,1)).*ones(15-size(xi,1),1)];  %fill the rest with the final point of the polygon so it draws properly
celly=[yi; yi(size(xi,1)).*ones(15-size(yi,1),1)];

for i=1:1:nZ    
    cellf(i)=sum(sum(pic(:,:,i).*uint16(bw)));
end
cellf=cellf/sum(sum(bw));   %per-pixel fluorescence

temp_pic=round(zprojWhiteLev*253)*meanproj_pic/max(max(meanproj_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
temp_pic(temp_pic>252)=252;
roi_pic=temp_pic.*(ones(size(savedroi_pic))-savedroi_pic)+254*savedroi_pic;
%roi_pic(bw)=255;    %add newly selected ROI as red
cla(handles.axes1);
image(roi_pic,'Parent',handles.axes1);
axis(handles.axes1, 'off', 'equal');
hold(handles.axes1,'on');
plot(handles.axes1,cellx,celly,'LineWidth',1); 

if ovrlyFrameState==1  
    temp_pic=round(ovrlyWhiteLev*253)*ovrly_pic/max(max(ovrly_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
    temp_pic(temp_pic2>252)=252;
    roi_pic=temp_pic.*(ones(size(savedroi_pic))-savedroi_pic)+254*savedroi_pic;
    cla(handles.axes4);
    image(roi_pic,'Parent',handles.axes4);
    axis(handles.axes4, 'off', 'equal');
    hold(handles.axes4,'on');
    plot(handles.axes4,cellx,celly,'LineWidth',1); 
else  
    if loadFrame==1   
    temp_pic=round(varWhiteLev*253)*picFrame/max(max(picFrame));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
    temp_pic(temp_pic>252)=252;
    roi_pic=temp_pic.*(ones(size(savedroi_pic))-savedroi_pic)+254*savedroi_pic;
    cla(handles.axes4);
    image(roi_pic,'Parent',handles.axes4);
    axis(handles.axes4, 'off', 'equal');
    hold(handles.axes4,'on');
    plot(handles.axes4,cellx,celly,'LineWidth',1); 
    else
    temp_pic=round(varWhiteLev*253)*var_pic/max(max(var_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
    temp_pic(temp_pic>252)=252;
    roi_pic=temp_pic.*(ones(size(savedroi_pic))-savedroi_pic)+254*savedroi_pic;
    cla(handles.axes4);
    image(roi_pic,'Parent',handles.axes4);
    axis(handles.axes4, 'off', 'equal');
    hold(handles.axes4,'on');
    plot(handles.axes4,cellx,celly,'LineWidth',1); 
    end
end

set(handles.text3,'String',[num2str(sum(sum(bw))) ' pixels. F(t=0)=' num2str(cellf(1)) '.']);

startframe=str2num(get(handles.edit7,'String'));
cla(handles.axes3);
plot(handles.axes3,[startframe:1:nZ],(cellf(startframe:nZ)-mean(cellf(startframe:nZ)))/mean(cellf(startframe:nZ)),'k');
axis(handles.axes3, 'tight');

if (get(handles.checkbox1,'Value')==1)  %automatically prompt for saving trace?
    filenameheader=get(handles.edit8,'String');
    cellnumber=get(handles.edit2,'String');
    cellxall=cellx-1;
    cellyall=celly-1;
    cellmask(:,:,str2num(cellnumber))=bw;
    save(strcat(pathname,filenameheader,'_cell',cellnumber,'.mat'),'cellf','cellxall','cellyall','bw','xcorrpic');
    set(handles.edit2,'String',num2str(str2num(cellnumber)+1));
    
    savedroi_pic=savedroi_pic | bw;
    roi_pic=round(zprojWhiteLev*253)*meanproj_pic/max(max(meanproj_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
    roi_pic(roi_pic>252)=252;
    roi_pic(savedroi_pic)=254;
    cla(handles.axes1);
    image(roi_pic,'Parent',handles.axes1);
    axis(handles.axes1, 'off', 'equal');
    
    roivar_pic=round(varWhiteLev*253)*var_pic/max(max(var_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
    roivar_pic(roivar_pic>252)=252;
    roivar_pic(savedroi_pic)=254;
    cla(handles.axes4);
    image(roivar_pic,'Parent',handles.axes4);
    axis(handles.axes4, 'off', 'equal');
end

% --- Executes on button press in savetraces.
function pushbutton_savetraces_Callback(hObject, eventdata, handles)
% hObject    handle to savetraces (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

global pic meanproj_pic savedroi_pic
global var_pic bw cellmask
global xcorrpic
global nX nY nZ
global cellf
global cellx celly
global pathname
global varWhiteLev zprojWhiteLev
global ovrly_pic ovrlyWhiteLev ovrlyFrameState 
global picFrame
global loadFrame

filenameheader=get(handles.edit8,'String');
cellnumber=get(handles.edit2,'String');
cellxall=cellx-1;
cellyall=celly-1;
cellmask(:,:,str2num(cellnumber))=bw;
save(strcat(pathname,filenameheader,'_cell',cellnumber,'.mat'),'cellf','cellxall','cellyall','bw');

if ovrlyFrameState==1 
    pathname_specCell=strcat(pathname,'SpecialCells\');
        if exist(pathname_specCell,'dir')~=7
            mkdir(pathname_specCell);
        end
    button=questdlg(strcat('Save to "',pathname_specCell,'" ?'),'Save Special ROI');
    if strcmp(button,'Yes')        
        save(strcat(pathname_specCell,filenameheader,'_cell',cellnumber,'.mat'),'cellf','cellxall','cellyall','bw');
    end
clear button    
end

set(handles.edit2,'String',num2str(str2num(cellnumber)+1));

savedroi_pic=savedroi_pic | bw;
roi_pic=round(zprojWhiteLev*253)*meanproj_pic/max(max(meanproj_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
roi_pic(roi_pic>252)=252;
roi_pic(savedroi_pic)=254;
cla(handles.axes1);
image(roi_pic,'Parent',handles.axes1);
axis(handles.axes1, 'off', 'equal');
if ovrlyFrameState==1
    roivar_pic=round(ovrlyWhiteLev*253)*ovrly_pic/max(max(ovrly_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
    roivar_pic(roivar_pic>252)=252;
    roivar_pic(savedroi_pic)=254;
    cla(handles.axes4);
    image(roivar_pic,'Parent',handles.axes4);
    axis(handles.axes4, 'off', 'equal');  
else
    if loadFrame==1   
    roivar_pic=round(varWhiteLev*253)*picFrame/max(max(picFrame));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
    roivar_pic(roivar_pic>252)=252;
    roivar_pic(savedroi_pic)=254;
    cla(handles.axes4);
    image(roivar_pic,'Parent',handles.axes4);
    axis(handles.axes4, 'off', 'equal');
    
    else
    roivar_pic=round(varWhiteLev*253)*var_pic/max(max(var_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
    roivar_pic(roivar_pic>252)=252;
    roivar_pic(savedroi_pic)=254;
    cla(handles.axes4);
    image(roivar_pic,'Parent',handles.axes4);
    axis(handles.axes4, 'off', 'equal');
    end
end

% --- Executes on button press in selectXCorr.
function selectXCorr_Callback(hObject, eventdata, handles)
% hObject    handle to savetraces (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
global pic meanproj_pic savedroi_pic
global var_pic bw cellmask
global xcorrpic
global nX nY nZ
global cellf
global cellx celly
global pathname
global varWhiteLev zprojWhiteLev ovrlyWhiteLev
global ovrly_pic ovrlyFrameState

if (get(handles.checkbox5,'Value')==1)  %automatically pick largest point of var for xcorr calculation
    roivar_pic=var_pic;
    roivar_pic(savedroi_pic)=NaN;   %do not pick points already used
    [val,idx]=max(roivar_pic(:));
    [celly cellx]=ind2sub(size(roivar_pic),idx);
else %let user select
    [cellx celly]=ginputc(1,'Color','r','LineWidth',1);    
end

boxLen=str2num(get(handles.edit9,'String'));
if isempty(boxLen)
    x1=1;
    x2=nX;
    y1=1;
    y2=nY;
else
    x1=round(cellx)-round(boxLen/2);
    x2=round(cellx)+round(boxLen/2);
    y1=round(celly)-round(boxLen/2);
    y2=round(celly)+round(boxLen/2);
    if x1<1
        x1=1;
    end
    if x2>nX
        x2=nX;
    end
    if y1<1
        y1=1;
    end
    if y2>nY
        y2=nY;
    end
end

xcorrpic=zeros(nY,nX);
for i=x1:x2
    for j=y1:y2
        %double floating faster than single floating...
        xcorrpic(j,i)=corr2(double(squeeze(pic(round(celly),round(cellx),:))),double(squeeze(pic(j,i,:))));
    end
end

%use percentile as estimate on threshold, can be manually recalc later
temp=xcorrpic(:);
temp=temp(temp>0);
lowXcorr=prctile(temp,90); %90th
highXcorr=1;
set(handles.edit5,'String',num2str(lowXcorr));
set(handles.edit3,'String',num2str(highXcorr));
    
cla(handles.axes6);
edges=[-1:0.02:1];
n=histc(xcorrpic(:),edges);
bar(handles.axes6,edges,n,'histc');
hold(handles.axes6);
plot(handles.axes6,[lowXcorr lowXcorr],[0 1.1*max(n)],'r','LineWidth',3);
plot(handles.axes6,[highXcorr highXcorr],[0 1.1*max(n)],'r','LineWidth',3);
axis(handles.axes6,[0 1 0 1.1*max(n(round(numel(n)*3/4):end))]);
hold(handles.axes6);

bw=(xcorrpic>lowXcorr) & (xcorrpic<=highXcorr);
for i=1:1:nZ    
    cellf(i)=sum(sum(pic(:,:,i).*uint16(bw)));
end
cellf=cellf/sum(sum(bw));   %per-pixel fluorescence

roi_pic=round(zprojWhiteLev*253)*meanproj_pic/max(max(meanproj_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
roi_pic(roi_pic>252)=252;
roi_pic(savedroi_pic)=254;
roi_pic(bw)=255;    %add newly selected ROI as red
cla(handles.axes1);
image(roi_pic,'Parent',handles.axes1);
axis(handles.axes1, 'off', 'equal');

set(handles.text3,'String',[num2str(sum(sum(bw))) ' pixels. F(t=0)=' num2str(cellf(1)) '.']);

startframe=str2num(get(handles.edit7,'String'));
cla(handles.axes3);
plot(handles.axes3,[startframe:1:nZ],(cellf(startframe:nZ)-mean(cellf(startframe:startframe+30)))/mean(cellf(startframe:startframe+30)),'k');
axis(handles.axes3, 'tight');

if ovrlyFrameState==1                       %draw ROI on Overlay Axis
    roiPic_overlay=round(ovrlyWhiteLev*253)*ovrly_pic/max(max(ovrly_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
    roiPic_overlay(roiPic_overlay>252)=252;
    roiPic_overlay(savedroi_pic)=254;
    roiPic_overlay(bw)=255;    %add newly selected ROI as red
    cla(handles.axes4);
    image(roiPic_overlay,'Parent',handles.axes4);
    axis(handles.axes4, 'off', 'equal');
end

if (get(handles.checkbox1,'Value')==1)  
    
    filenameheader=get(handles.edit8,'String');   %automatically prompt for saving trace...
    cellnumber=get(handles.edit2,'String');
    cellxall=cellx-1;
    cellyall=celly-1;
    cellmask(:,:,str2num(cellnumber))=bw;
    save(strcat(pathname,filenameheader,'_cell',cellnumber,'.mat'),'cellf','cellxall','cellyall','bw','xcorrpic');
    set(handles.edit2,'String',num2str(str2num(cellnumber)+1));
    
    savedroi_pic=savedroi_pic | bw;
    roi_pic=round(zprojWhiteLev*253)*meanproj_pic/max(max(meanproj_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
    roi_pic(roi_pic>252)=252;
    roi_pic(savedroi_pic)=254;
    cla(handles.axes1);
    image(roi_pic,'Parent',handles.axes1);
    axis(handles.axes1, 'off', 'equal');
    
    roivar_pic=round(varWhiteLev*253)*var_pic/max(max(var_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
    roivar_pic(roivar_pic>252)=252;
    roivar_pic(savedroi_pic)=254;
    cla(handles.axes4);
    image(roivar_pic,'Parent',handles.axes4);
    axis(handles.axes4, 'off', 'equal');    
end

% --- Executes on button press in RecalcXcorr.
function RecalcXcorr_Callback(hObject, eventdata, handles)
% hObject    handle to RecalcXcorr (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

global pic meanproj_pic savedroi_pic
global var_pic bw
global xcorrpic
global nX nY nZ
global cellf
global cellx celly
global pathname
global varWhiteLev zprojWhiteLev

lowXcorr=str2num(get(handles.edit5,'String'));
highXcorr=str2num(get(handles.edit3,'String'));

cla(handles.axes6);
edges=[-1:0.02:1];
n=histc(xcorrpic(:),edges);
bar(handles.axes6,edges,n,'histc'); 
hold(handles.axes6);
plot(handles.axes6,[lowXcorr lowXcorr],[0 1.1*max(n)],'r','LineWidth',3);
plot(handles.axes6,[highXcorr highXcorr],[0 1.1*max(n)],'r','LineWidth',3);
axis(handles.axes6,[0 1 0 1.1*max(n(round(numel(n)*3/4):end))]);
hold(handles.axes6);

bw=(xcorrpic>lowXcorr) & (xcorrpic<=highXcorr);
for i=1:1:nZ    
    cellf(i)=sum(sum(pic(:,:,i).*uint16(bw)));
end
cellf=cellf/sum(sum(bw));   %per-pixel fluorescence

roi_pic=round(zprojWhiteLev*253)*meanproj_pic/max(max(meanproj_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
roi_pic(roi_pic>252)=252;
roi_pic(savedroi_pic)=254;
roi_pic(bw)=255;    %add newly selected ROI as red
cla(handles.axes1);
image(roi_pic,'Parent',handles.axes1);
axis(handles.axes1, 'off', 'equal');

set(handles.text3,'String',[num2str(sum(sum(bw))) ' pixels. F(t=0)=' num2str(cellf(1)) '.']);

startframe=str2num(get(handles.edit7,'String'));
cla(handles.axes3);
plot(handles.axes3,[startframe:1:nZ],(cellf(startframe:nZ)-mean(cellf(startframe:startframe+30)))/mean(cellf(startframe:startframe+30)),'k');
axis(handles.axes3, 'tight');

% --- Executes on button press in redrawVarPic.
function redrawVarPic_Callback(hObject, eventdata, handles)
% hObject    handle to redrawVarPic (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

global pic meanproj_pic savedroi_pic
global var_pic bw
global xcorrpic
global nX nY nZ
global cellf
global cellx celly
global pathname
global varWhiteLev zprojWhiteLev
global ovrly_pic ovrlyWhiteLev
global ovrlyFrameState
global loadFrame
global frameNumToLoad
global picFrame

if ovrlyFrameState==1
    ovrlyWhiteLev=str2num(get(handles.edit10,'String'));
    cla(handles.axes4);    
    temp_pic=uint16(round(ovrlyWhiteLev*253)*ovrly_pic/max(max(ovrly_pic)));
    temp_pic(temp_pic>=252)=252;
    temp_pic(savedroi_pic)=254;                                              %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
    image(temp_pic,'Parent',handles.axes4);                         
    axis(handles.axes4, 'off', 'equal');
    
else
    %New part of script
    if loadFrame==1
    frameNumToLoad=str2num(get(handles.edit13,'String'));
    varWhiteLev=str2num(get(handles.edit10,'String'));
    picFrame = double(pic(:,:,frameNumToLoad));
    picFrameTemp=round(varWhiteLev*253)*picFrame/max(max(picFrame)); 
    picFrameTemp(picFrameTemp>252)=252;
    picFrameTemp(savedroi_pic)=254;    
    image(picFrameTemp,'Parent',handles.axes4);    
    axis(handles.axes4, 'off', 'equal');
    
    else        
    varWhiteLev=str2num(get(handles.edit10,'String'));
    cla(handles.axes4);
    temp_pic=uint16(round(varWhiteLev*253)*var_pic/max(max(var_pic)));
    temp_pic(temp_pic>=252)=252;
    temp_pic(savedroi_pic)=254;
    image(temp_pic,'Parent',handles.axes4);
    axis(handles.axes4, 'off', 'equal');
    end

end;

% --- Executes on button press in RedrawZProjPic.
function RedrawZProjPic_Callback(hObject, eventdata, handles)
% hObject    handle to RedrawZProjPic (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

global pic meanproj_pic savedroi_pic
global var_pic bw
global xcorrpic
global nX nY nZ
global cellf
global cellx celly
global pathname
global varWhiteLev zprojWhiteLev


zprojWhiteLev=str2num(get(handles.edit11,'String'));
cla(handles.axes1);
temp_pic=round(zprojWhiteLev*253)*meanproj_pic/max(max(meanproj_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
temp_pic(temp_pic>252)=252;
temp_pic(savedroi_pic)=254;
image(temp_pic,'Parent',handles.axes1);
axis(handles.axes1, 'off', 'equal');


% --- Executes on button press in loadoldROI.
function loadoldROI_Callback(hObject, eventdata, handles)
% hObject    handle to loadoldROI (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

global pic meanproj_pic savedroi_pic
global var_pic bw cellmask
global xcorrpic
global nX nY nZ
global cellf
global cellx celly
global pathname
global varWhiteLev zprojWhiteLev
global loadFrame
global picFrame

numOldROIs=str2num(get(handles.edit12,'String'));
savedroi_pic=false(nY,nX);  %mask of all the saved roi
cellmask=false(nY,nX);

for i=1:numOldROIs
    filenameheader=get(handles.edit8,'String');
    load(strcat(pathname,filenameheader,'_cell',int2str(i),'.mat'))
    
    savedroi_pic=savedroi_pic | bw;
    
    cellmask(:,:,i)=bw;
end    

set(handles.edit2,'String',num2str(numOldROIs+1));

roi_pic=round(zprojWhiteLev*253)*meanproj_pic/max(max(meanproj_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
roi_pic(roi_pic>252)=252;
roi_pic(savedroi_pic)=254;
cla(handles.axes1);
image(roi_pic,'Parent',handles.axes1);
axis(handles.axes1, 'off', 'equal');

if loadFrame==1
roivar_pic=round(varWhiteLev*253)*picFrame/max(max(picFrame));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
roivar_pic(roivar_pic>252)=252;
roivar_pic(savedroi_pic)=254;
cla(handles.axes4);
image(roivar_pic,'Parent',handles.axes4);
axis(handles.axes4, 'off', 'equal'); 
else    
roivar_pic=round(varWhiteLev*253)*var_pic/max(max(var_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
roivar_pic(roivar_pic>252)=252;
roivar_pic(savedroi_pic)=254;
cla(handles.axes4);
image(roivar_pic,'Parent',handles.axes4);
axis(handles.axes4, 'off', 'equal');
end

% --- Executes on button press in calcNeuropil.
function calcNeuropil_Callback(hObject, eventdata, handles)
% hObject    handle to calcNeuropil (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

global pic meanproj_pic savedroi_pic
global var_pic bw cellmask
global xcorrpic
global nX nY nZ
global cellf
global cellx celly
global pathname
global varWhiteLev zprojWhiteLev

disp('Getting neuropil data...')

for i=1:size(cellmask,3)
    [column,row]=find(cellmask(:,:,i)==1);
    centroidx(i)=mean(row);     %cell location centroid, x
    centroidy(i)=mean(column);  %cell location centroid, y
end
totalcellmask=(sum(cellmask,3)>0);  %spatial mask for all cells
            
for i=1:size(cellmask,3)
    %for each cell, find the associated neighboring neuropil area, an annulus defined by r1 and r2
    r1=2*sqrt(sum(sum(cellmask(:,:,i)))/pi);  %inner ring, 2x cell radius
    r2=3*sqrt(sum(sum(cellmask(:,:,i)))/pi);  %outer ring, 3x cell radius
    neuropilmask(:,:,i)=zeros(size(cellmask(:,:,i)));
    for x=1:nX
        for y=1:nY
            if (((x-centroidx(i))^2 + (y-centroidy(i))^2) > r1^2) && (((x-centroidx(i))^2 + (y-centroidy(i))^2) < r2^2)
                if x>=1 && x<=nX && y>=1 && y<=nY
                    neuropilmask(y,x,i)=1;      %the spatial mask for neuropil
                end
            end
        end
    end
    %remove from neuropil spatial mask those pixels that are part of ROIs of neurons
    neuropilmask(:,:,i)=neuropilmask(:,:,i) & ~(totalcellmask);
    clear r1 r2;
    
%     %Global thresholding
%     %remove from neuropil spatial mask those pixels that are putative branches based on thresholding
%     branchmask = meanproj_pic;
%     thresh = prctile(meanproj_pic(:),50); %global percentile thresholding for
%     branchmask(branchmask<=thresh)=0; 
%     branchmask(branchmask>thresh)=1;        
%     neuropilmask(:,:,i)=neuropilmask(:,:,i) & ~(branchmask); 
    
%Local thresholding
%find the fluorescence of the proposed neuropil(donut) area before calculating actual
%neuropil without any branches/bright regions
    for t=1:size(pic,3)
        temp=double(pic(:,:,t));
        tempNeuropilf(:,:,t)=temp.*neuropilmask(:,:,i);        
    end
    tempNeuropilfProj = mean(tempNeuropilf,3); %mean projection of neuropil f
    thresh = prctile(tempNeuropilfProj(tempNeuropilfProj>1),50); %percentile thresholding of local neuropil
    branchmask = tempNeuropilfProj;
    branchmask(branchmask<=thresh)=0; 
    branchmask(branchmask>thresh)=1; 
    neuropilmask(:,:,i)=neuropilmask(:,:,i) & ~(branchmask);    
    
    %find the fluorescence of the neuropil area
    for t=1:size(pic,3)
        temp=pic(:,:,t);
        neuropilf(t)=sum(temp(neuropilmask(:,:,i)==1));       
        clear temp;
    end

    filenameheader=get(handles.edit8,'String');
    subtractmask=neuropilmask(:,:,i);
    neuropilf=neuropilf/sum(sum(subtractmask)); %per-pixel fluorescence
    save(strcat(pathname,filenameheader,'_cell',int2str(i),'.mat'),'neuropilf','subtractmask','-append');
    
    disp(['... neuropil for cell ' int2str(i)]);
end
totalneuropilmask=(sum(neuropilmask,3)>0);  %spatial mask for all neuropil
disp('Done saving all data');

roi_pic=round(zprojWhiteLev*253)*meanproj_pic/max(max(meanproj_pic));   %because 254 set to yellow (for old ROI); 255 is set to red (for new ROI)
roi_pic(roi_pic>252)=252;
roi_pic(savedroi_pic)=254;
roi_pic(totalneuropilmask)=255;
cla(handles.axes1);
image(roi_pic,'Parent',handles.axes1);
axis(handles.axes1, 'off', 'equal');

% --- Executes on button press in toggle_overlay.

function toggle_overlay_Callback(hObject, eventdata, handles)
% hObject    handle to toggle_overlay (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
% Hint: get(hObject,'Value') returns toggle state of toggle_overlay

global pic savedroi_pic 
global var_pic
global varWhiteLev
global ovrly_pic ovrlyWhiteLev
global ovrlyFrameState

button_state = get(hObject,'Value');
if button_state==get(hObject,'Max')
   if isempty(ovrly_pic)
     [ovrly_fname, ovrly_pathname]=uigetfile('C:\Users\KWANLAB\Desktop\Image Analysis','Load Z-Projection','*.tif');
     ovrly_pic=imread([ovrly_pathname ovrly_fname],'tif');  %load overlay z-stack
   end
   ovrlyWhiteLev=str2num(get(handles.edit10,'String'));  
   cla(handles.axes4);
   temp_pic=uint16(round(ovrlyWhiteLev*253)*ovrly_pic/max(max(ovrly_pic)));
   ovrlyFrameState=1;
elseif button_state == get(hObject,'Min')
    varWhiteLev=str2num(get(handles.edit10,'String'));                                      %bring back Variance:
    cla(handles.axes4);
    temp_pic=uint16(round(varWhiteLev*253)*var_pic/max(max(var_pic)));
    ovrlyFrameState=0;
end

temp_pic(temp_pic>252)=252;
temp_pic(savedroi_pic)=254;
image(temp_pic,'Parent',handles.axes4);
axis(handles.axes4, 'off', 'equal');

%disp(button_state);
Overlay_state=ovrlyFrameState

% --- Executes on button press in radiobutton SelectAxis_Callback.
function SelectAxis_Callback(hObject, eventdata, handles)
% hObject    handle to AxisSelect (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
% Hint: get(hObject,'Value') returns toggle state of AxisSelect

global selectAxis

selectAxis=get(hObject,'Value');

%------------------------------------------------------
function edit1_Callback(hObject, eventdata, handles)

function edit1_CreateFcn(hObject, eventdata, handles)
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end

function checkbox1_Callback(hObject, eventdata, handles)

function edit2_Callback(hObject, eventdata, handles)

function edit2_CreateFcn(hObject, eventdata, handles)
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end

function edit3_Callback(hObject, eventdata, handles)

function edit3_CreateFcn(hObject, eventdata, handles)
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end

function edit4_Callback(hObject, eventdata, handles)

function edit4_CreateFcn(hObject, eventdata, handles)
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end

function edit5_Callback(hObject, eventdata, handles)

function edit5_CreateFcn(hObject, eventdata, handles)
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end

function edit6_Callback(hObject, eventdata, handles)

function edit6_CreateFcn(hObject, eventdata, handles)
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end

function edit7_Callback(hObject, eventdata, handles)

function edit7_CreateFcn(hObject, eventdata, handles)
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end

function checkbox3_Callback(hObject, eventdata, handles)

function edit8_Callback(hObject, eventdata, handles)

function edit8_CreateFcn(hObject, eventdata, handles)
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end

function checkbox4_Callback(hObject, eventdata, handles)

function checkbox5_Callback(hObject, eventdata, handles)






function edit9_Callback(hObject, eventdata, handles)
% hObject    handle to edit9 (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

% Hints: get(hObject,'String') returns contents of edit9 as text
%        str2double(get(hObject,'String')) returns contents of edit9 as a double


% --- Executes during object creation, after setting all properties.
function edit9_CreateFcn(hObject, eventdata, handles)
% hObject    handle to edit9 (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    empty - handles not created until after all CreateFcns called

% Hint: edit controls usually have a white background on Windows.
%       See ISPC and COMPUTER.
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end



function edit10_Callback(hObject, eventdata, handles)
% hObject    handle to edit10 (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

% Hints: get(hObject,'String') returns contents of edit10 as text
%        str2double(get(hObject,'String')) returns contents of edit10 as a double


% --- Executes during object creation, after setting all properties.
function edit10_CreateFcn(hObject, eventdata, handles)
% hObject    handle to edit10 (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    empty - handles not created until after all CreateFcns called

% Hint: edit controls usually have a white background on Windows.
%       See ISPC and COMPUTER.
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end





function edit11_Callback(hObject, eventdata, handles)
% hObject    handle to edit11 (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

% Hints: get(hObject,'String') returns contents of edit11 as text
%        str2double(get(hObject,'String')) returns contents of edit11 as a double


% --- Executes during object creation, after setting all properties.
function edit11_CreateFcn(hObject, eventdata, handles)
% hObject    handle to edit11 (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    empty - handles not created until after all CreateFcns called

% Hint: edit controls usually have a white background on Windows.
%       See ISPC and COMPUTER.
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end



function edit12_Callback(hObject, eventdata, handles)
% hObject    handle to edit12 (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

% Hints: get(hObject,'String') returns contents of edit12 as text
%        str2double(get(hObject,'String')) returns contents of edit12 as a double


% --- Executes during object creation, after setting all properties.
function edit12_CreateFcn(hObject, eventdata, handles)
% hObject    handle to edit12 (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    empty - handles not created until after all CreateFcns called

% Hint: edit controls usually have a white background on Windows.
%       See ISPC and COMPUTER.
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end







% --- If Enable == 'on', executes on mouse press in 5 pixel border.
% --- Otherwise, executes on mouse press in 5 pixel border or over edit10.
function edit10_ButtonDownFcn(hObject, eventdata, handles)
% hObject    handle to edit10 (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)


% --- If Enable == 'on', executes on mouse press in 5 pixel border.
% --- Otherwise, executes on mouse press in 5 pixel border or over redrawVarPic.
function redrawVarPic_ButtonDownFcn(hObject, eventdata, handles)
% hObject    handle to redrawVarPic (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)


% --- Executes on button press in loadFrame.
function loadFrame_Callback(hObject, eventdata, handles)
% hObject    handle to loadFrame (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)
global loadFrame

loadFrame=get(hObject,'Value');
% Hint: get(hObject,'Value') returns toggle state of loadFrame



function edit13_Callback(hObject, eventdata, handles)
% hObject    handle to edit13 (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    structure with handles and user data (see GUIDATA)

% Hints: get(hObject,'String') returns contents of edit13 as text
%        str2double(get(hObject,'String')) returns contents of edit13 as a double


% --- Executes during object creation, after setting all properties.
function edit13_CreateFcn(hObject, eventdata, handles)
% hObject    handle to edit13 (see GCBO)
% eventdata  reserved - to be defined in a future version of MATLAB
% handles    empty - handles not created until after all CreateFcns called

% Hint: edit controls usually have a white background on Windows.
%       See ISPC and COMPUTER.
if ispc && isequal(get(hObject,'BackgroundColor'), get(0,'defaultUicontrolBackgroundColor'))
    set(hObject,'BackgroundColor','white');
end
