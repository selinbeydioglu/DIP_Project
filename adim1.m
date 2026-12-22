% adim1_duzeltilmis.m - Sentetik test: sahte fark ve hizalama doğrulamasi
clear; clc; close all;

klasor = fullfile('dis_rontgenleri/', 'sekil7');
img = imread(fullfile(klasor, 'dis_16_once.png'));
if size(img,3) == 3, img = rgb2gray(img); end
[h, w] = size(img);

%% A) Açılış slaytı: aynı görüntü, 5 piksel kayma
[base, follow, info] = make_synthetic_local(img, 'tx', 5);
D = follow - base;
alan = info.validMask & imerode(base > 2/255, strel('disk', 5));

figure('Name', 'A) 5 px kayma', 'Position', [100 100 1300 420]);
subplot(1,3,1); imshow(base);   title('Başlangıç');
subplot(1,3,2); imshow(follow); title('Aynı görüntü, 5 px kaymış');
subplot(1,3,3); imagesc(D); axis image off;
colormap(gca, bluewhiteorange_local(256)); clim([-0.5 0.5]); colorbar;
title('Doğrudan fark: sahte değişim');
fprintf('A) Ortalama |fark| (geçerli alan): %.4f\n', mean(abs(D(alan))));

%% B) Hizalama kodunu bilinen dönüşümle sına
[base, follow, info] = make_synthetic_local(img, 'tx', 4.6, 'ty', -3.2, ...
                                            'theta', 2, 'scale', 1.02, 'noise', 0.005);

% Başlangıç koordinatında 8 nokta; hizalamada 5'i, kontrolde 3'ü kullanılır
oran = [0.20 0.30; 0.80 0.25; 0.50 0.50; 0.25 0.80; 0.75 0.80; 0.10 0.55; 0.90 0.55; 0.50 0.15];
basePts   = oran .* [w h];
followPts = transformPointsForward(info.tform, basePts);   % takipteki gerçek konumlar

rng(2);
tiklamaSigma = 1;                      % elle tıklama hatasını taklit eder (piksel)
basePtsT   = basePts   + tiklamaSigma*randn(size(basePts));
followPtsT = followPts + tiklamaSigma*randn(size(followPts));

egitim = 1:5;  kontrol = 6:8;
t = fitgeotform2d(followPtsT(egitim,:), basePtsT(egitim,:), 'similarity');

hataTik = vecnorm(transformPointsForward(t, followPtsT(kontrol,:)) - basePtsT(kontrol,:), 2, 2);
hataGercek = vecnorm(transformPointsForward(t, followPts(kontrol,:)) - basePts(kontrol,:), 2, 2);
fprintf('B) Kontrol hatası, tıklanan noktalara göre: ortalama %.2f px\n', mean(hataTik));
fprintf('B) Kontrol hatası, gerçek konumlara göre:   ortalama %.2f px\n', mean(hataGercek));

hizali = imwarp(follow, t, 'bilinear', 'OutputView', imref2d([h w]));
gecerli = imwarp(info.validMask, t, 'nearest', 'OutputView', imref2d([h w]));
gecerli = imerode(gecerli & (base > 2/255), strel('disk', 5));

Dsonra  = hizali - base;
for sigma = [0 0.5 1 1.5]
    if sigma == 0, b = base; f = hizali;
    else, b = imgaussfilt(base, sigma); f = imgaussfilt(hizali, sigma); end
    fprintf('sigma %.1f | ortalama |fark|: %.4f\n', sigma, mean(abs(f(gecerli) - b(gecerli))));
end
Donce   = follow - base;
fprintf('B) Ortalama |fark|: hizalamadan önce %.4f | sonra %.4f\n', ...
        mean(abs(Donce(gecerli))), mean(abs(Dsonra(gecerli))));

figure('Name', 'B) Hizalama sınaması', 'Position', [100 100 1000 420]);
subplot(1,2,1); imagesc(Donce);  axis image off; colormap(gca, bluewhiteorange_local(256));
clim([-0.5 0.5]); title('Hizalamadan önce');
subplot(1,2,2); imagesc(Dsonra); axis image off; colormap(gca, bluewhiteorange_local(256));
clim([-0.5 0.5]); colorbar; title('Hizalamadan sonra');
%% C2) Eşik yüzdesi, yumuşatma ve alan eleme etkisi
yuzdeler = [95 99 99.9];
sigmalar = [0 1];
minAlan  = 100;
fprintf('\n genlik | sigma | yuzde | esik   | bulunan yama (%%) | yanlis pozitif (piksel) | IoU\n');
for a = [0.15 0.05]
    [~, followP, infoP] = make_synthetic_local(img, 'tx',4.6,'ty',-3.2,'theta',2,'scale',1.02, ...
        'noise',0.005,'patch',true,'patchAmp',a,'patchCenter',[w*0.45 h*0.45],'patchRadius',25);
    hizaliP = imwarp(followP, t, 'bilinear', 'OutputView', imref2d([h w]));
    % Yamali yama maskesini once gercek takip goruntusune, sonra
    % tahmini hizalamayla baslangic koordinatlarina tasiyoruz.
    patchFollow = imwarp(infoP.patchMask, infoP.tform, 'nearest', ...
                         'OutputView', imref2d([h w]));
    gercek = imwarp(patchFollow, t, 'nearest', ...
                    'OutputView', imref2d([h w])) & gecerli;

    for s = sigmalar
        if s == 0, b = base; f0 = hizali; fP = hizaliP;
        else, b = imgaussfilt(base, s); f0 = imgaussfilt(hizali, s); fP = imgaussfilt(hizaliP, s);
        end
        d0 = sort(abs(f0(gecerli) - b(gecerli)));
        for yz = yuzdeler
            esik  = d0(ceil(yz/100*numel(d0)));
            maske = bwareaopen(((fP - b) > esik) & gecerli, minAlan, 8);
            tp  = nnz(maske & gercek);
            fpx = nnz(maske & ~gercek);
            iou = tp / nnz(maske | gercek);
            fprintf(' %.2f   | %.1f   | %4.1f  | %.4f | %5.1f            | %6d                  | %.2f\n', ...
                a, s, yz, esik, 100*tp/nnz(gercek), fpx, iou);
        end
    end
end

% σ = 0 ve σ = 1 için yanlış pozitif bölgelerin nerede olduğuna bak (genlik 0.15 için)

%% C3) Yama genliği taraması: 10 farklı tıklama gerçekleşmesi, açık ve koyu yama
genlikler = [0.05 0.08 0.10 0.15 0.25];
tohumlar  = 1:10;
s = 1;  yz = 99.9;  minAlan = 100;
G = imgaussfilt(base, s);
fprintf('\n isaret | genlik | bulunan %% (ort) | yanlis pozitif piksel (ort) | IoU ort | IoU en kotu\n');
for isaret = [1 -1]
    for a = genlikler
        bul = zeros(numel(tohumlar),1); fpx = bul; iou = bul;
        for k = 1:numel(tohumlar)
            rng(100 + tohumlar(k));
            bT = basePts   + tiklamaSigma*randn(size(basePts));
            fT = followPts + tiklamaSigma*randn(size(followPts));
            tk = fitgeotform2d(fT(egitim,:), bT(egitim,:), 'similarity');
            gk = imwarp(info.validMask, tk, 'nearest', 'OutputView', imref2d([h w]));
            gk = imerode(gk & (base > 2/255), strel('disk', 5));

            % Referans çifti (yamasız) ve yamalı çift, bağımsız gürültüyle
            hz0 = imgaussfilt(imwarp(follow, tk, 'bilinear', 'OutputView', imref2d([h w])), s);
            [~, followP, infoP] = make_synthetic_local(img, 'tx',4.6,'ty',-3.2,'theta',2, ...
                'scale',1.02,'noise',0.005,'patch',true,'patchAmp',isaret*a, ...
                'patchCenter',[w*0.45 h*0.45],'patchRadius',25,'seed',50+k);
            hzP = imgaussfilt(imwarp(followP, tk, 'bilinear', 'OutputView', imref2d([h w])), s);

            d0 = sort(abs(hz0(gk) - G(gk)));
            esik = d0(ceil(yz/100*numel(d0)));
            % Gercek yama maskesi kaynak koordinatindadir. Once sentetik
            % cekim donusumunu, sonra her tekrarin tahmini hizalamasini uygula.
            patchFollow = imwarp(infoP.patchMask, infoP.tform, 'nearest', ...
                                 'OutputView', imref2d([h w]));
            gercek = imwarp(patchFollow, tk, 'nearest', ...
                            'OutputView', imref2d([h w])) & gk;
            maske  = bwareaopen((isaret*(hzP - G) > esik) & gk, minAlan, 8);

            bul(k) = 100*nnz(maske & gercek)/nnz(gercek);
            fpx(k) = nnz(maske & ~gercek);
            iou(k) = nnz(maske & gercek)/nnz(maske | gercek);
        end
        fprintf('  %+d    | %.2f   | %5.1f           | %7.0f                     | %.2f    | %.2f\n', ...
            isaret, a, mean(bul), mean(fpx), mean(iou), min(iou));
    end
end
%% ---- Yerel fonksiyonlar: dosyanın en sonunda kalmalı ----
function [base, follow, info] = make_synthetic_local(img, p)
arguments
    img
    p.tx (1,1) double = 5
    p.ty (1,1) double = 0
    p.theta (1,1) double = 0
    p.scale (1,1) double = 1
    p.gain (1,1) double = 1
    p.offset (1,1) double = 0
    p.noise (1,1) double = 0
    p.patch (1,1) logical = false
    p.patchAmp (1,1) double = 0.15
    p.patchCenter (1,2) double = [NaN NaN]
    p.patchRadius (1,1) double = 20
    p.seed (1,1) double = 1
end
rng(p.seed);
if size(img,3) == 3, img = rgb2gray(img); end
base = im2double(img);
[h, w] = size(base);

patchMask = false(h, w);
src = base;
if p.patch
    c = p.patchCenter;
    if any(isnan(c)), c = [w/2 h/2]; end
    [X, Y] = meshgrid(1:w, 1:h);
    patchMask = (X-c(1)).^2 + (Y-c(2)).^2 <= p.patchRadius^2;
    src(patchMask) = min(src(patchMask) + p.patchAmp, 1);
end

cx = (w+1)/2; cy = (h+1)/2;
th = deg2rad(p.theta);
R  = [p.scale*cos(th) -p.scale*sin(th) 0; p.scale*sin(th) p.scale*cos(th) 0; 0 0 1];
Tc = [1 0 cx; 0 1 cy; 0 0 1];
Tt = [1 0 p.tx; 0 1 p.ty; 0 0 1];
A  = Tt * Tc * R / Tc;
tform = affinetform2d(A);

outView = imref2d([h w]);
warped = imwarp(src, tform, 'bilinear', 'OutputView', outView, 'FillValues', 0);
valid  = imwarp(ones(h,w), tform, 'bilinear', 'OutputView', outView, 'FillValues', 0) > 0.999;
valid  = imerode(valid, strel('disk', 2));

follow = p.gain*warped + p.offset + p.noise*randn(h,w);
follow = min(max(follow, 0), 1);

info.tform = tform;  info.A = A;
info.validMask = valid;  info.patchMask = patchMask;  info.params = p;
end

function cmap = bluewhiteorange_local(n)
c1 = [0.12 0.35 0.80]; c2 = [1 1 1]; c3 = [0.95 0.55 0.10];
t = linspace(0,1,n)';
cmap = zeros(n,3);
for k = 1:3
    cmap(:,k) = interp1([0 0.5 1], [c1(k) c2(k) c3(k)], t);
end
end