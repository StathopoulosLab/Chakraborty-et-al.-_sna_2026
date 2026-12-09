%this version subtracts last few frames from max projection 

clear
close all
im = imread('184_m.tif'); %insert maximum intensity projection
im1 = imread('184_f.tif');%insert maximum projection from final frames
bkg = imread('185_b.tif');%insert backgound image
S = "data_184";

imj = im - im1;
imshow(imj,[])
comim = imj;  
comim = mat2gray(comim); 
imshow(comim,[])
Thr = input('choose threshold '': ');
comim (comim<Thr) = 0;

bw = comim;
se = strel('disk', 5);
bw = imclose(bw, se);
imshow(bw,[])
bw = imfill(bw, 'holes');
bw = medfilt2(bw);
imshow(bw,[])
bw = imclearborder(bw); 

[BMsk,LMsk] = bwboundaries(bw,'noholes');
BM = BMsk;
for i =1:1:size(BMsk,1)
    BM(i,2) = {i};
end
BM = BM(cellfun(@(x) numel(x) >= 1000, BMsk),1:2);
statsMsk = regionprops(LMsk,'PixelIdxList');
h1 = figure;
imshow(comim,[]); % plot out all cell candidates on DIC image
set(h1,'units','normalized','outerposition',[0.5 0 0.5 1])
hold on
for b1=1:size(BM,1)
    Mskpxlist = BM{b1,1};
    plot(Mskpxlist(:,2),Mskpxlist(:,1),'b');
    cell_y = Mskpxlist(1,1); cell_x = Mskpxlist(1,2);
    metric_string = int2str(BM{b1,2});
    %metric_string = int2str(b1);
    text(cell_x-5,cell_y-5,metric_string,'Color','r','FontSize',12,'FontWeight','bold');
end
hold off;

proceed = input('continue analysing? no=0/ yes=1: ');
if proceed ==1
% choose the mask
Mskchs = input('choose the Mask index ([idx]) : ');
cltormv = ones(size(BMsk,1),1); cltormv(Mskchs) = 0;
if isempty(statsMsk(cltormv>0))
Mskidx = cell2mat(struct2cell(statsMsk(cltormv>0)));
else
Mskidx = cell2mat(struct2cell(statsMsk(cltormv>0))');
end
close all

bw = imbinarize(comim,0);
imshow(bw)
cellMsk5 = bw;
if ~isempty(Mskidx)
    cellMsk5(Mskidx)= 0;
end
cellMsk_perim = bwperim(cellMsk5);

Mskpxlist = BMsk{Mskchs,1};
end
imf = im(:,:,1);

figure;
imagesc(bkg);
axis image;
colormap gray;
title('Draw polygon around central patch');
roi = drawpolygon();
mask = createMask(roi);
bkg = double(bkg);
bk = mean(bkg(mask));


imf = double(imf) - bk;

imf(~cellMsk5) = 0;
imf(imf<0) = 0;
% subplot(2,4,1)
% imshow((imf),[])
Exp1 = sum(imf,'all');
imshow(im, [])
hold on
plot(Mskpxlist(:,2),Mskpxlist(:,1),'b');

clearvars -except S Exp1 imf im Mskpxlist
save(S, '-v7.3');  