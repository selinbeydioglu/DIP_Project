% adim_dis36.m  -  Dis 36 (yeni cift): hizalama, parlaklik duzeltmesi, fark haritasi
% Guncel raporda sunulan Dis 36 deneyleri ve sonuc hesaplamalari.
clear; clc; close all;
diary('konsol_ciktisi.txt');     % konsola yazılan her şeyi dosyaya kaydeder

%% 1) Goruntuler
klasor = 'yeni_makale';            % dosyalarin oldugu klasoru duzenle
once  = imread(fullfile(klasor, 'dis36_0ay.png'));
sonra = imread(fullfile(klasor, 'dis36_12ay.png'));
if size(once,3)  == 3, once  = rgb2gray(once);  end
if size(sonra,3) == 3, sonra = rgb2gray(sonra); end
once = double(once);  sonra = double(sonra);

%% 2) Noktalar [x y], MATLAB indeksi (1'den baslar). 1-6 hizalama, 7-10 bagimsiz kontrol
onceNokta  = [151 171; 181 181; 271 171; 331 161; 391 161; 269 389; ...
    231 171; 401 181; 161 201; 197 383];
sonraNokta = [163.7 166.5; 190.8 178.5; 282.6 167.5; 343.9 158.8; 404.2 162.9; 277.7 391.0; ...
    241.7 170.1; 412.9 180.5; 171.3 198.6; 205.1 381.9];
egitim = 1:6;  kontrol = 7:10;

t = fitgeotform2d(sonraNokta(egitim,:), onceNokta(egitim,:), 'similarity');
hata = vecnorm(transformPointsForward(t, sonraNokta) - onceNokta, 2, 2);
fprintf('Hizalama noktalari ort. hata: %.2f px\n', mean(hata(egitim)));
fprintf('Bagimsiz kontrol hatalari: %s | ort %.2f, en buyuk %.2f px\n', ...
    mat2str(hata(kontrol)', 3), mean(hata(kontrol)), max(hata(kontrol)));
A = t.A;
fprintf('Olcek %.4f | donme %.2f derece\n', sqrt(A(1,1)^2 + A(2,1)^2), atan2d(A(2,1), A(1,1)));

ref = imref2d(size(once));
hizali  = imwarp(sonra, t, 'bilinear', 'OutputView', ref);
gecerli = imwarp(true(size(sonra)), t, 'nearest', 'OutputView', ref) & (once > 3);
gecerli(386:end, 1:66) = false;                       % 'a' harfi
gecerli = imerode(gecerli, strel('square', 9));

%% 3) Parlaklik referans pencereleri (28x28, sol ust kose [x y]) - inceleme alani disinda
w = 28;
refXY = [388 380; 430 170; 458 170];
ma = zeros(3,1);  mc = zeros(3,1);  refMaske = false(size(once));
for k = 1:3
    r = refXY(k,2):refXY(k,2)+w-1;   s = refXY(k,1):refXY(k,1)+w-1;
    ma(k) = mean(once(r,s), 'all');  mc(k) = mean(hizali(r,s), 'all');
    refMaske(r,s) = true;
end
ofset = mean(mc - ma);
p = polyfit(ma, mc, 1);                               % takip = p(1)*baslangic + p(2)
fprintf('Referans ort. (baslangic): %s | (takip): %s\n', mat2str(ma',4), mat2str(mc',4));
fprintf('Yalniz ofset: %+.1f gri, kalan hata %.2f | kazanc+ofset: %.3f*a %+.1f, kalan hata %.2f\n', ...
    ofset, mean(abs(mc-(ma+ofset))), p(1), p(2), mean(abs(mc-polyval(p,ma))));
duzeltilmis = (hizali - p(2)) / p(1);                 % takibi baslangic olcegine getir

%% 4) Fark haritasi (sigma = 1) ve esik
D = imgaussfilt(duzeltilmis, 1) - imgaussfilt(once, 1);
% Inceleme alani: kok ve periapikal kemik (kron disarida). Genis kutu icin: 151:400, 96:330
satir = 261:400;  sutun = 121:300;
incele = false(size(once));  incele(satir, sutun) = true;  incele = incele & gecerli;
refGecerli = refMaske & gecerli;
esik = prctile(abs(D(refGecerli)), 99.9);
acilma    = bwareaopen((D >  esik) & incele, 100, 8);
koyulasma = bwareaopen((D < -esik) & incele, 100, 8);
fprintf('Esik: %.1f gri | isaretli alan: %.1f%% | acilma %d px, koyulasma %d px\n', esik, ...
    100*nnz(acilma|koyulasma)/nnz(incele), nnz(acilma), nnz(koyulasma));

%% 5) Sekiller
cm = interp1([0 0.5 1], [0.12 0.35 0.80; 1 1 1; 0.95 0.55 0.10], linspace(0,1,256));
figure('Name','Noktalar','Position',[50 50 1300 450]);
subplot(1,2,1); imshow(sonra, [0 255]); hold on; title('Bir yil sonra');
plot(sonraNokta(egitim,1), sonraNokta(egitim,2), 'c+', 'MarkerSize', 12);
plot(sonraNokta(kontrol,1), sonraNokta(kontrol,2), 'yo', 'MarkerSize', 10);
subplot(1,2,2); imshow(once, [0 255]); hold on; title('Baslangic');
plot(onceNokta(egitim,1), onceNokta(egitim,2), 'c+', 'MarkerSize', 12);
plot(onceNokta(kontrol,1), onceNokta(kontrol,2), 'yo', 'MarkerSize', 10);

figure('Name','Hizalama kontrolu'); imshowpair(once, hizali, 'falsecolor');
title(sprintf('Bagimsiz kontrol hatasi: ort %.2f px', mean(hata(kontrol))));

figure('Name','Fark haritasi','Position',[50 50 1300 450]);
subplot(1,3,1); imagesc(hizali - once, 'AlphaData', gecerli); axis image off; colormap(gca, cm); clim([-100 100]); title('Duzeltme oncesi');
subplot(1,3,2); imagesc(D, 'AlphaData', gecerli); axis image off; colormap(gca, cm); clim([-100 100]); colorbar; title('Duzeltme sonrasi');
subplot(1,3,3); imshow(once, [0 255]); hold on; title(sprintf('Fark adaylari | esik %.1f gri', esik));
contour(acilma, [0.5 0.5], 'Color', [0.95 0.55 0.10], 'LineWidth', 1.5);
contour(koyulasma, [0.5 0.5], 'Color', [0.12 0.35 0.80], 'LineWidth', 1.5);
rectangle('Position', [sutun(1) satir(1) numel(sutun) numel(satir)], 'EdgeColor', 'w', 'LineStyle', '--');

%% 6) Gercek goruntu uzerinde yama sinamasi
% adim_dis36.m dosyasinin EN SONUNA ekle (D, esik, duzeltilmis, once, incele degiskenlerini kullanir).
% Hizalanmis ve duzeltilmis takip goruntusune bilinen yapay bir fark ekler, yontemin bulup bulmadigina bakar.
genlikler = [26 38 60];                              % eklenen fark, gri seviye (baslangic olcegi)
merkezler = [211 356; 160 300; 255 300; 255 360];    % [x y], inceleme kutusunun icinde 4 konum
yaricap   = 22;
[X, Y] = meshgrid(1:size(once,2), 1:size(once,1));

baz = bwareaopen((abs(D) > esik) & incele, 100, 8);  % yama olmadan da isaretlenen alan
fprintf('\nYama olmadan isaretlenen alan: %d px (inceleme alani %d px)\n', nnz(baz), nnz(incele));
fprintf('isaret | genlik | bulunan %% (ort) | IoU ort | IoU en kotu\n');

isaretler = [1 -1];                                  % 1: acilma, -1: koyulasma
sonuc = zeros(2, numel(genlikler), 2);               % (isaret, genlik, [bulunan IoU])
for si = 1:2
    isaret = isaretler(si);
    for gi = 1:numel(genlikler)
        bulunan = zeros(size(merkezler,1), 1);  iou = bulunan;
        for k = 1:size(merkezler,1)
            pm = ((X - merkezler(k,1)).^2 + (Y - merkezler(k,2)).^2 <= yaricap^2) & incele;
            yamali = duzeltilmis;
            yamali(pm) = yamali(pm) + isaret*genlikler(gi);
            D2 = imgaussfilt(yamali, 1) - imgaussfilt(once, 1);
            m = bwareaopen((isaret*D2 > esik) & incele, 100, 8);
            bulunan(k) = 100 * nnz(m & pm) / nnz(pm);
            iou(k)     = nnz(m & pm) / nnz(m | pm);
        end
        sonuc(si, gi, :) = [mean(bulunan) mean(iou)];
        fprintf('  %+d   | %5.0f  | %6.1f          | %.2f    | %.2f\n', ...
            isaret, genlikler(gi), mean(bulunan), mean(iou), min(iou));
    end
end

figure('Name', 'Yama sinamasi');
plot(genlikler, squeeze(sonuc(1,:,2)), '-o', 'Color', [0.95 0.55 0.10], 'LineWidth', 2); hold on;
plot(genlikler, squeeze(sonuc(2,:,2)), '-o', 'Color', [0.12 0.35 0.80], 'LineWidth', 2);
xlabel('Eklenen yapay fark (gri seviye)');  ylabel('Ortalama IoU');
ylim([0 1]);  grid on;  legend('Acilma', 'Koyulasma', 'Location', 'northwest');
title('Gercek goruntu uzerinde yama sinamasi');



%% 6) Minimum alan esigi karsilastirmali yama testi
% Bu bolum, ana analiz betiginin sonunda calistirilmalidir.
% Gerekli degiskenler: once, duzeltilmis, D, esik, incele
% Herhangi biri yoksa once ana hizalama betigini calistir.

gerekliDegiskenler = {'once','duzeltilmis','D','esik','incele'};
for ii = 1:numel(gerekliDegiskenler)
    assert(exist(gerekliDegiskenler{ii},'var') == 1, ...
        'Eksik degisken: %s. Once ana analiz betigini calistir.', ...
        gerekliDegiskenler{ii});
end

alanEsikleri = [100 300 600];
genlikler = [26 38 60];
merkezler = [211 356; 160 300; 255 300; 255 360]; % [x y]
yaricap = 22;
isaretler = [1 -1]; % +1 acilma, -1 koyulasma

assert(isequal(size(once),size(duzeltilmis),size(D),size(incele)), ...
    'once, duzeltilmis, D ve incele boyutlari ayni olmali.');
assert(islogical(incele) && any(incele(:)), ...
    'incele degiskeni bos olmayan mantiksal maske olmali.');
assert(all(merkezler(:,1) >= 1 & merkezler(:,1) <= size(once,2)) && ...
       all(merkezler(:,2) >= 1 & merkezler(:,2) <= size(once,1)), ...
    'Yama merkezlerinden biri goruntu disinda.');

[X,Y] = meshgrid(1:size(once,2),1:size(once,1));

% Yama eklenmeden, her alan esiginde gorulen mevcut fark pikselleri.
taban = cell(numel(alanEsikleri),1);
for ai = 1:numel(alanEsikleri)
    taban{ai} = bwareaopen((abs(D) > esik) & incele, alanEsikleri(ai), 8);
end

fprintf('\nMinimum alan esigi karsilastirmali yama testi\n');
fprintf('Isaret | Genlik | Min alan | Bulunan %% | IoU ort. | IoU en kotu | Taban px\n');

satirSayisi = numel(isaretler)*numel(genlikler)*numel(alanEsikleri);
Isaret = zeros(satirSayisi,1);
Genlik_gri = zeros(satirSayisi,1);
MinAlan_px = zeros(satirSayisi,1);
Bulunan_ort_yuzde = zeros(satirSayisi,1);
IoU_ort = zeros(satirSayisi,1);
IoU_en_kotu = zeros(satirSayisi,1);
Taban_isaretli_px = zeros(satirSayisi,1);
Yama_disi_isaretli_px = zeros(satirSayisi,1);
r = 0;

for si = 1:numel(isaretler)
    isaret = isaretler(si);

    for gi = 1:numel(genlikler)
        genlik = genlikler(gi);
        bulunan = zeros(size(merkezler,1),numel(alanEsikleri));
        iou = bulunan;
        yamaDisi = bulunan;

        for k = 1:size(merkezler,1)
            pm = ((X-merkezler(k,1)).^2 + ...
                  (Y-merkezler(k,2)).^2 <= yaricap^2) & incele;
            assert(nnz(pm) > 0,'Yama maskesi inceleme alaninin disinda kaldi.');

            yamali = duzeltilmis;
            yamali(pm) = yamali(pm) + isaret*genlik;

            D2 = imgaussfilt(yamali,1) - imgaussfilt(once,1);
            aday = (isaret*D2 > esik) & incele;

            for ai = 1:numel(alanEsikleri)
                m = bwareaopen(aday,alanEsikleri(ai),8);
                kes = nnz(m & pm);
                birlesim = nnz(m | pm);

                bulunan(k,ai) = 100*kes/nnz(pm);
                if birlesim > 0
                    iou(k,ai) = kes/birlesim;
                end
                yamaDisi(k,ai) = nnz(m & ~pm);
            end
        end

        for ai = 1:numel(alanEsikleri)
            r = r+1;
            Isaret(r) = isaret;
            Genlik_gri(r) = genlik;
            MinAlan_px(r) = alanEsikleri(ai);
            Bulunan_ort_yuzde(r) = mean(bulunan(:,ai));
            IoU_ort(r) = mean(iou(:,ai));
            IoU_en_kotu(r) = min(iou(:,ai));
            Taban_isaretli_px(r) = nnz(taban{ai} & incele);
            Yama_disi_isaretli_px(r) = mean(yamaDisi(:,ai));

            fprintf('%+d      | %6.0f | %8d | %8.1f | %8.2f | %11.2f | %7d\n', ...
                isaret,genlik,alanEsikleri(ai),Bulunan_ort_yuzde(r), ...
                IoU_ort(r),IoU_en_kotu(r),Taban_isaretli_px(r));
        end
    end
end

yamaTablosu = table(Isaret,Genlik_gri,MinAlan_px,Bulunan_ort_yuzde, ...
    IoU_ort,IoU_en_kotu,Taban_isaretli_px,Yama_disi_isaretli_px);
disp(yamaTablosu);

% Sonuclari CSV olarak kaydet.
if exist('sonucKlasoru','var') == 1 && isfolder(sonucKlasoru)
    csvDosyasi = fullfile(sonucKlasoru,'yama_alan_esigi_karsilastirmasi.csv');
else
    csvDosyasi = fullfile(pwd,'yama_alan_esigi_karsilastirmasi.csv');
end
writetable(yamaTablosu,csvDosyasi);
fprintf('CSV kaydedildi: %s\n',csvDosyasi);

% IoU cizgileri: her isaret ve genlik icin alan esigini karsilastir.
figure('Name','Yama testi - minimum alan esigi');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
renkler = lines(numel(genlikler));

for si = 1:numel(isaretler)
    nexttile;
    hold on;
    for gi = 1:numel(genlikler)
        sec = Isaret == isaretler(si) & Genlik_gri == genlikler(gi);
        [xDeger,ord] = sort(MinAlan_px(sec));
        yDeger = IoU_ort(sec);
        yDeger = yDeger(ord);
        plot(xDeger,yDeger,'-o','Color',renkler(gi,:), ...
            'LineWidth',1.8,'DisplayName',sprintf('%d gri',genlikler(gi)));
    end
    xticks(alanEsikleri);
    xlim([min(alanEsikleri)-25 max(alanEsikleri)+25]);
    ylim([0 1]);
    grid on;
    xlabel('Minimum bilesen alani (piksel)');
    ylabel('Ortalama IoU');
    if isaretler(si) == 1
        title('Yapay acilma');
    else
        title('Yapay koyulasma');
    end
    legend('Location','best');
end

kb = bwareaopen((D < -esik) & incele, 300, 8);        % yama olmadan kalan koyulasma
cc = bwconncomp(kb, 8);
st = regionprops(cc, 'Area', 'Centroid');
for i = 1:cc.NumObjects
    fprintf('Bilesen %d: alan %d px, merkez x=%.0f y=%.0f\n', i, st(i).Area, st(i).Centroid(1), st(i).Centroid(2));
end
figure; imshow(once, [0 255]); hold on;
contour(kb, [0.5 0.5], 'Color', [0.12 0.35 0.80], 'LineWidth', 1.5);
rectangle('Position', [sutun(1) satir(1) numel(sutun) numel(satir)], 'EdgeColor', 'w', 'LineStyle', '--');
title('Yama olmadan kalan koyulasma bolgeleri');

diary off;
figs = findall(0, 'Type', 'figure');
for k = 1:numel(figs)
    ad = matlab.lang.makeValidName(figs(k).Name);
    if isempty(ad), ad = sprintf('sekil_%d', figs(k).Number); end
    exportgraphics(figs(k), [ad '.png'], 'Resolution', 200);
end
T = table((1:10)', onceNokta(:,1), onceNokta(:,2), sonraNokta(:,1), sonraNokta(:,2), hata, ...
    [repmat("hizalama",6,1); repmat("kontrol",4,1)], ...
    'VariableNames', {'No','Once_x','Once_y','Sonra_x','Sonra_y','Hata_px','Rol'});
writetable(T, 'dis36_noktalar_tablosu.csv');