# 05 Transfer、分類器、傳動、離合器、主凸輪、自動停機

抽取日期：2026-12-22。對象：Mergenthaler Linotype Model 31（30 em 標準機為主，42 em 差異另註）。

## 0. 讀法

**標籤**
- `[原文]` 逐字短引
- `[轉述]` 依文字改寫，數值照原文
- `[看圖]` 由圖判讀，附把握程度
- `[推算]` 由其他印刷值計算，**來源沒有印這個數字**

**來源縮寫**（皆在 `research/raw/`）

| 縮寫 | 檔案 | 頁碼換算 | 核對方式 |
|---|---|---|---|
| LMP17、19、21、22、23 | `lmp/LMP-chapterNN.pdf` | PDF p1＝印刷 232、264、276、286、290 | 頁面影像 |
| C52 | `archive/LinotypePartsCatalogNo52…` | PDF＝印刷＋18 | 頁面影像 |
| C51 | `archive/LinotypePartsCatalogNo51…Pt2`（1952） | PDF＝印刷－233 | 頁面影像 |
| GM4 | `archive/LinotypeGeneralMaintenancePartIV` | 用 djvu.txt 行號 | **只有 OCR** |
| HL | `archive/HardingLoomis…1958` | 用 djvu.txt 行號 | **只有 OCR** |

- 適用機型：C52 為 Models 5、29–36；C51 為 Models 5、29–32，逐列有機型欄。LMP 為通用說明書，主要圖面不一定是 Model 31，下文未特別註明者視為「通用，30 em 機」。
- C51 **Pt1** 只對 OCR 文字 grep 過齒數／rpm／馬力／O.D.，沒有相關結果；頁面未逐頁讀。
- C52 印刷 138/139（42 em cams 圖）、146（馬達圖）、148/149 沒有看影像。
- C52 p.136 提醒：訂凸輪必須給機型與序號，圖上料號只供確認名稱。因此凸輪料號不能當成某一台 31 的確定料號。

## 1. 最重要的數值

| 項目 | 數值 | 性質 | 出處 |
|---|---|---|---|
| Driving pulley 轉速 | 72 rpm | [轉述] | LMP21 p.276 起 |
| 傳動軸：凸輪軸 | 11：1 | [轉述] | LMP21；GM4 OCR 亦為 11 to 1 |
| 主凸輪軸轉速 | 約 6½ 轉（行）／分 | [轉述]；72/11＝6.55 [推算] | LMP21 |
| No.9 凸輪大齒輪 | 132 齒 | [原文]「has 132 teeth in it」 | LMP22 p.287 |
| 傳動軸小齒輪 | 12 齒 | [推算] 132/11 | 目錄未印齒數 |
| 齒輪式 driving pulley C-1188 | 256 齒、螺旋齒、面寬 15/16" | [轉述] | C52 p.129 |
| 馬達小齒輪 | 19–28 齒（27 除外），面寬 1 1/16" | [轉述] | C52 p.147 |
| Intermediate shaft C-1400 | 長 22 3/8"（Models 5、31） | [轉述] | C52 p.133 |
| Second elevator lever shaft B-223 | 長 23 1/8"（30 em） | [轉述] | C51 p.273 |
| Transfer finger 定位 | 5⅝"（30 em）；7⅝"（42 em） | [轉述] | LMP17 p.236–237，Fig.4-17 |
| 離合器咬合間隙 | 15/32"；1/32" | [轉述]，圖上亦標 | LMP21 p.277，Fig.1-21 |
| Channel entrance partition | 編號 1–92 | [轉述] 編號；總數 92 片為 [推算] | C51 p.339 |

---

## A. 傳動鏈

### A1. 三種驅動方式（LMP21 p.276）
[轉述] 可由線軸皮帶、獨立馬達皮帶，或馬達小齒輪直接驅動 pulley 緣上的大齒輪；書中認為最後一種最好。

**建模建議：採齒輪式**（C-1188＋geared motor）。C52 把它列為現行零件，另有 V-belt 版本。

### A2. 齒輪式驅動
- 馬達（C52 p.144–145）：C-1192（A.C. 50–60 cycle，110 V）、C-1193（220 V）、C-1221（D.C. 115 V）、C-1223（D.C. 230 V）。
- 馬達小齒輪（C52 p.147）：C-1234 19T、C-1235 20T、C-1209 21T、C-1189 22T、C-1986 23T、C-1304 24T、C-2064 25T、C-1264 26T、C-1497 28T；鍵 C-836。
- [推算] 若 pulley 為 72 rpm，齒面線速為 72×256＝18432 齒／分，則小齒輪轉速為：19T≈970、20T≈922、22T≈838、24T≈768、28T≈658 rpm。**目錄沒有印馬達轉速，也沒有說哪一齒數配哪一種馬達。**
- [看圖，把握高] C-1188 為 4 輻、輪緣一側有細齒、另一側為供離合皮革接觸的光面內圓，輻間有油杯（C52 p.128；LMP21 Fig.1-21）。

### A3. V-belt 驅動（C52 p.150–153）
馬達 1725 rpm（driven pulley C-2131）或 1425 rpm（C-2185）；經 jack shaft C-2135。jack shaft belt C-2127 內周 64"。

SPEED 表（**此表明列行速，表示同機可做成 6⅔–12 行／分**）：

| 行／分 | 馬達輪料號（5/8" 孔／3/4" 孔） | O.D. | 1725 rpm 皮帶 | 1425 rpm 皮帶 |
|---|---|---|---|---|
| 6⅔ | C-2132／C-2163 | 2.750" | C-2129 | C-2186 |
| 8 | C-2158／C-2164 | 3.300" | C-2128 | C-2186 |
| 9 | C-2205／C-2204 | 4.200"（照印；大於 10 行的 4.000"，疑似誤印） | C-2128 | C-2186 |
| 10 | C-2160／C-2166 | 4.000" | C-2128 | C-2129 |
| 11 | C-2207／C-2206 | 4.300" | C-2157 | C-2129 |
| 12 | C-2162／C-2168 | 5.200" | C-2157 | C-2129 |

皮帶長：C-2129 46"、C-2128 48"、C-2157 51"、C-2186 43"。

### A4. 傳動軸與小齒輪（C52 p.128–129；LMP21 Fig.1-21）
- 軸分兩段：中空主軸 C-1477（裝離合器），與帶小齒輪的短軸 C-230（30 em），用錐銷連接。
- 銷 C-98 為 5/16"×1 7/8"。42 em 的小齒輪軸 C-1447 尺寸 A＝4 1/8"，C-1831 A＝3 3/8"。
- [看圖，把握低] 小齒輪可見側約 6 齒，與 12 齒相容，無法精數。

**由 Fig.1-21 量得的比例（圖為剖視圖，僅作佔位）**：以離合鼓外圓＝14½"（舊機資料，見第 9 節）校正，約 62.8 px/in。
- 大齒輪外徑約 16.9"
- 小齒輪外徑約 1.8"、齒面寬約 1.7"

[推算，把握低] 小齒輪外徑約 1.8"、12 齒，接近 8 DP（外徑 1.75"）。若成立，132 齒大齒輪節圓約 16.5"、外徑約 16.75"。**DP 沒有任何來源印出**，請以照片複核。

### A5. Intermediate shaft（C52 p.132–135）
- 軸 C-1400，22 3/8"（Models 5、31）。
- 由主傳動輪側的平皮帶 C-1661 驅動，軸上輪為 C-584。
- 軸上另有：鍵盤驅動輪 H-2075、assembler 皮帶用螺旋傘齒輪組 D-2628／D-2629、assembler driving belt pulley D-2627（O.D. 4 1/16"，5、29–32）、分類器驅動輪 C-1402（O.D. 4 1/2"）。
- C-1402 在 C52 p.133 沒有機型限制；另列專用號的是 29、30（C-1974）、30、32、34、36（C-1978）、35（C-2095）、36（C-2096），都不含 31，所以 31 用 C-1402。O.D. 印在 p.132 圖上。
- Idler pulley C-1623 及支架 C-1620／C-1621（29–36，含 31）。

### A6. 皮帶走向與比例
- [轉述] 分類器由 intermediate shaft 用長皮帶驅動（LMP19 p.264）。
- [看圖，把握高] 分類器皮帶為圓皮帶、輪槽為 V 形；LMP19 Fig.1-19 的 pulley 有兩道槽，皮帶在其中一槽。C51 p.304 的前視圖可見輪面至少三道凸緣（即兩槽），一致。
- C51 p.313：分類器皮帶總成 G-2379（31、32），扣鉤 C-476。
- 比例：只查到 4 1/2"（分類器）與 4 1/16"（assembler）兩個 O.D.，**從動輪直徑與各軸轉速查不到**，不能算出 Model 31 分類器轉速。
- HL 的實測（OCR，Model 15，非 31）：6½ 行／分、intermediate shaft 4" pulley 時，鍵盤膠輥 350 rpm、delivery belt pulley 750 rpm；作者希望 delivery belt 低於 600 rpm，鍵盤 275–280 rpm（行 4960–4992 一帶）。

---

## B. 離合器與自動停機（LMP21 p.276–285）

### B1. 構造（Fig.1-21，p.277）

| 圖號 | 零件 | 料號（C52 p.129、131） | 說明 |
|---|---|---|---|
| 1 | driving shaft | C-1477 | 端部中空、有縱向槽 |
| 2 | clutch arm | C-1476 | 以鍵 C-1475 固定並夾緊 |
| 3 | friction shoe ×2 | C-125 | 在 clutch arm 端滑動 |
| 4 | leather buffer ×2 | C-18 | 厚約 .125"，4 孔 [看圖] |
| 5 | buffer screw | C-231 | 8-32×5/16" |
| 6 | friction link ×2 | C-126 | 與 collar 7 組成肘節（toggle） |
| 7 | link collar | C-232 | |
| 8 | clutch rod | C-233 | 裝 collar C-117 |
| 10 | clutch spring | C-4 | 張力 16 磅；尺寸查不到（見第 8 節） |
| 11 | rod collar | C-117 | |
| 12 | spring adjusting bushing | C-1299 | 旋入軸端 |
| 14 | flange screw（長） | C-1444 | 穿過軸槽，連接 rod 與 flange |
| 15 | clutch flange | C-8 | 可沿軸滑動 |
| 60 | link pins ×4 | C-23、C-209 | 1/4"×15/16"、1/4"×1 1/16" |

### B2. 動作
1. 停機時 forked lever 38 把 flange 15 往右推，經長螺絲 14 拉 rod 8，肘節收起，皮革離開 pulley 內緣。
2. 鬆開 forked lever 後，彈簧 10 推 rod，肘節伸直，兩塊皮革壓上 pulley 內圓，軸隨之轉動。
3. pulley 一直旋轉；只有 clutch arm 與軸會起停。
4. normal 停機位置，clutch arm 應與地板平行（水平）。

**動畫用行程**：flange 15 的軸向行程來源沒有直接印。咬合時 flange 與 bearing 19 間隙為 15/32"，另一側與 forked lever 間隙 1/32"。

### B3. 停機連桿鏈（Fig.4-21，p.280）
stopping pawl 24（No.10 凸輪上）→ upper stopping lever 26（支點銷 29）→ 螺絲 33 → lower stopping lever 27（支點銷 30）→ 端部 39 → forked lever 35 的臂 37（支點 stud 36）→ 叉端 38 → flange 15 → 離合脫開。

### B4. 間隙

| 位置 | 數值 | 出處 |
|---|---|---|
| Bearing 19 ↔ flange 15（咬合） | 15/32" | Fig.1-21 |
| Flange 15 ↔ forked lever（咬合） | 1/32" | Fig.1-21 |
| 兩 pawl 與 cam 面 | 15/16" | p.279，Fig.2-21、3-21 |
| pawl 壓在 upper lever 上的量 | 1/4" | 同上 |
| vertical lever 51 推開 pawl 後，pawl 離 lever 26 | 1/16" | LMP21 |
| vertical lever 平時離 pawl | 1/64" | LMP21 |
| eccentric stud 52 ↔ arm 55 | 1/32" | Fig.6-21 |
| lower lever 39 ↔ forked lever arm 37 | 1/32" | Fig.5-21 |
| safety pawl 推開量 | 1/16" | LMP21 |
| 彈簧張力 | 16 磅 | LMP21 |

### B5. 兩個 pawl
- **Stopping pawl** C-188（總成 C-190）：每轉一圈回到 normal 時壓下 upper lever 而停機。
- **Safety pawl** C-1268（總成 C-1269）：transfer 沒有到位時停機；由 transfer cam lever 端的 buffer 推開才不停機。
- 兩者皆為長方塊，尾端叉口鉸接（hinge pin C-122），由壓簧 C-52 推出。C-52：外徑 19/32"、長 1½"、線徑 .045"、10 圈（C52 p.162 Table 24）。
- [看圖，把握高] C-190 外加可調板 C-51，C-1269 則有三支螺絲（C52 p.142）。

### B6. 手柄（Fig.7-21，p.282）
- starting and stopping lever 46（E-147）→ link 48（E-149）→ connecting rod 66（E-152）→ vertical starting lever 51（BB-392）→ 推開 pawl。
- 手柄推到底會過死點自鎖。
- vise automatic 經 connecting bar 44（E-406）接入同一機構。

---

## C. 主凸輪

### C1. 軸向順序（LMP22 p.286–287，Fig.1-22）
編號由**機後看、右往左**。

| No. | 名稱 | 形狀 | 從動件 |
|---|---|---|---|
| 1 | First elevator cam | 極不規則的開放式輪廓，大凸葉、有輻條，直徑看來最大 [看圖，把握中] | first elevator lever roll |
| 2 | Distributor shifter cam | 小扁鋼板凸輪，鎖在 mold turning cam 鑄件側面 | cam rider 81 |
| 3 | Mold turning cam | 圓盤上鎖長、短兩段齒條；另有制動 shoe | mold turning pinion |
| 4 | Vise closing cam | 與 3 同一鑄件，圓緣 | vise closing lever |
| 5 | Justification cam | 與 6 同一鑄件 | justification lever |
| 6 | Second elevator cam | 大型薄緣、開窗輪輻，約半圈為高位 [看圖，把握中] | cam lever roll B-309 |
| 7 | Pot pump cam | 與 8 同一鑄件，帶可換 shoe | pump lever roll |
| 8 | Pot cam | 緣上鎖一段以多支螺絲固定的 shoe | pot lever roll |
| 9 | Mold cam and driving gear | 132 齒圓周；側面有溝槽凸輪 | mold cam lever roll |
| 10 | Delivery and elevator transfer cam | 寬緣、開窗；內側另有凸輪面 110；帶兩個 pawl | delivery lever roll、transfer cam lever roll |

**鑄件分組**（C52 p.136–137）：1 獨立；2 小件；3＋4 一件（C-1550）；5＋6 一件；7＋8 一件；9 一件；10 一件（C-1565）。建模時應做成 6 個主要鑄件，不是 10 片分離的圓盤。

Model 31 相關料號（仍須按序號確認）：
- justification and second elevator cam：C-1552、C-1886、C-1895（後兩者標 5、31、32）
- cam shaft and cams assembled：C-1587；C-2000（標 5、31、32）
- pot and pump cam：C-1553、C-1990；first elevator cam：C-1586、C-1981

### C2. 有印的尺寸

| 項目 | 數值 | 出處 |
|---|---|---|
| Cam shaft collar C-91 寬度 D（分級） | 2.020"、2.015"、2.010"、2.005"、2.000"、1.995" | C52 p.143 |
| Cam bolts | C-54 7 5/16"；C-798 4 1/8"；C-1567 7 15/16"；C-1570 1 1/2" | C52 p.137 |
| Set screws | C-87 1/2"-12×1"；C-89 5/8"-11×1 1/4" | C52 |
| Bracket screws | A-3 3/4"-10×2 3/4"；A-464 3/4"-10×3 1/4" | C52 p.143 |
| Segment screw C-1501 | p.137 印 2 7/32"；p.143 印 27/32"，目錄自相矛盾。圖上看來是短螺絲，27/32" 較合理 | C52 |

[推算，把握低] cam bolts 的長度可當鑄件組軸向總厚的上限參考，但目錄沒有說哪支穿過哪幾件。

### C3. 模盤齒段（C52 p.142）
- 短段 C-218 轉模盤 ¼ 圈，長段 C-219 轉 ¾ 圈（LMP22）。
- [看圖，把握中] 放大影像數得短段約 7 個凸齒、長段約 21 個凸齒，兩端另有端塊，誤差 ±1。7：21 正好是 1：3，與 ¼：¾ 相符。**目錄沒有印齒數**。
- [看圖，把握高] 長段 4 個固定孔，短段 2 個。

### C4. 查不到
十個凸輪的外徑、寬度、升程曲線與角度，以及各 roll 直徑，在 LMP22 全章、C52 印刷 136–137、140–143 都沒有數值。LMP22 p.288–289 有 22 步動作順序，但沒有角度。

---

## D. Second elevator（LMP17 p.242–244，Fig.11-17；C51 p.272–277）

### D1. 構造

| 零件 | 料號（31） | 尺寸 |
|---|---|---|
| Second elevator lever（長臂 25） | B-488（30 em；5、31、32）／B-540（42 em） | 臂長查不到 |
| Cam lever 61 | B-307（30 em） | 臂長查不到 |
| Cam roll 64 | B-309（5、31、32） | 直徑查不到 |
| Lever shaft 62 | B-223／B-542 | 23 1/8" 長（30 em）；28 23/32"（42 em） |
| 安全壓簧 68 | B-4 | 外徑 1 1/16"、長 1 5/8"、線徑 3/16"、5 圈 |
| Adjusting bolt 69 | B-3 | 1/2"-12；長度印 25/32"，與圖不符，疑誤印 |
| Starting spring 78 | B-238 | 外徑 1 1/32"、長 13"、線徑 .175"、47 圈 |
| Elevator 總成 | G-2041 | |
| Elevator bar | G-1821（30 em） | 長度、齒形尺寸查不到 |
| Bar plate 28 | G-136 | 中央缺口寬約 15/16"（LMP17 p.249） |
| Bar link 26 | G-1269（31、32） | 近方形框 |
| Link hinge pin rod | G-70 | 1/8"×2 13/32" |
| Stop pin | B-13 | 1/4"×2 3/8" |
| Delivery pawl spring | G-78 | 外徑 11/64"、長 3/4"、線徑 .016"、12 圈 |
| Bar link spring G-183（拉簧） | G-183 | 外徑 3/8"、長 5"、線徑 .045" |
| Safety pawl 73 | B-331（5、31、32） | |
| Upper guide | G-1354（5、31、32） | |

彈簧尺寸出自 C51 p.410（Table 29，壓簧）與 p.411（Table 30，拉簧），已用高解析影像核對。

### D2. 動作
- cam lever 與長臂同在軸 62 上，但不是剛接：以 lug 66/67 間的硬壓簧 68 與 bolt 69 傳力，卡住時可讓位。
- 上升由 No.6 凸輪推；下降靠重力，starting spring 協助啟動。
- **Transfer 位置**：bar plate 坐在 intermediate channel 上，roll 剛離開 cam 70。
- **Distributor 位置（normal）**：elevator 全升，adjusting bolt 69 應可用手自由轉動。
- 到達上方時，link 26 背面 71 由 upper guide 的凸輪面引導就位；下方由 lower guide 35 套入 bar plate 缺口（約 15/16"）。
- **Safety pawl**（p.244）：delivery cam 76 外緣小凸輪 75 在 elevator 應開始下降的前一刻推開 pawl 73，只留夠 hub 凸起 72 通過的時間。elevator 若延遲下降，pawl 會擋住凸起 72，elevator 停在上方，須由操作員用手慢慢放下。
- 停在上方位置期間，壓簧 68 一直處於壓縮狀態，roll 64 在凸輪 70 的高位段滾動，bar 保持不動（p.244）。

### D3. 與 second elevator 有關的對位
- bar 右端 pawl 11 底面與 second elevator bar 最下齒同線（LMP17）。
- GM4（OCR）：transfer 點時 starting spring 末端與 collar 齊平。

### D4. 查不到
臂長、擺動角、支點的機座座標、bar 長度與齒數。找過 LMP17 全章、C51 p.272–277。C51 各圖縮尺不保證相同，**不可以用 B-223 的長度去換算 B-488**。建議由整機側視圖（安裝圖）量取。

---

## E. Transfer slide 與 spaceband lever（LMP17 p.232–242，Fig.4、7、8、9-17；C51 p.262–267）

### E1. 連桿（Fig.9-17，p.240，最值得看的一張）
- Transfer lever 36（B-358）銷在前後向水平軸 37（B-113）前端，經 link 22（D-222）推 transfer slide 20（D-463）。
- 軸中段 hook lever 38，由大拉簧 39（B-50）往上拉。**彈簧做功，凸輪只控制速度與位置。**
- 軸後端短 cam lever 40（B-292），split hub 兩螺絲夾緊，帶 roll 41（B-61；29–32），靠在 No.10 凸輪的面 110。
- Spaceband lever 42（B-359）支在較低的軸 45（B-112）。
- Turnbuckle 43（B-654／B-826）把 transfer lever 的短彎臂 44 接到 spaceband lever；左右螺紋 eyebolt 為 B-55、B-56。
- 結果：兩桿**相向**運動，同時靠近、同時分開。

大拉簧 B-50：外徑 1 3/8"、簧身長 8.160"、線徑 .160"（C51 p.411）。

### E2. 位置與行程

| 項目 | 數值 | 出處 |
|---|---|---|
| normal：finger 21 右側 → channel front plate 31 左端 | 5⅝"（30 em）；7⅝"（42 em） | Fig.4-17，p.236–237 |
| 最靠近：finger 與 spaceband pawl 槽端 | 1/8" | Fig.7-17 |
| 右極限 | finger 切口與 first elevator back jaw 右端齊平 | LMP17，螺絲 49 調 |
| releasing lever 17 端升到凸起 18 上方 | 1/32" | Fig.4-17 |
| finger 上切口深 | 1/8"（HL，OCR，未核對） | HL |

[推算] slide 的行程至少為 5⅝"（30 em），總行程沒有印。

### E3. 兩段行程（動畫順序）
1. First elevator 升到頂，second elevator 降到 channel；螺絲 24 壓下 releasing lever，釋放 slide。
2. **第一行程**：roll 41 沿凸輪下降，slide 向右把整行推進 intermediate channel；spaceband lever 同時向左。
3. 兩者部分退回，second elevator 提起字模（字模齒掛在 bar 上），spacebands 留下。
4. **第二行程**：兩桿更靠近，pawl 53 越過並勾住 spacebands。
5. 回到 normal，pawl 53 把 spacebands 向右拉回 spaceband box。

- Guide rail 76 左端鉸接、右端下彎；pawl 的凸起 77 向左時走軌上，向右時走軌下。
- Latch 58 可扣住 transfer，用於重鑄。

### E4. 其他零件
D-3154 finger、D-3158 slide＋finger、B-471 slide adjusting screw（8-32×7/8"）、B-235 spring buffer、B-243 spaceband pawl（30）、B-104 pawl spring（外徑 7/32"、長 1 3/16"、線徑 .020"、13 圈）、D-148 releasing lever、D-154 spring（外徑 7/16"、長 2 1/4"、線徑 .028"、12 圈）、D-6688 channel front plate、D-6690 back plate。

---

## F. Distributor shifter（LMP17 p.245，Fig.12-17；C51 p.278–281）

- **鏈**：cam 80（C-132，No.2）→ rider 81（B-76）→ 安全壓簧 83（B-75）→ 臂 84 → 長扁鋼 lever 85（B-313）→ link 86／rod 87（B-634）→ slide 91（G-1589）→ 推字模進 distributor box。
- **方向**：凸輪把 slide 往左**退**；大拉簧 B-79 把 slide 往右**推**字模。因此推字模的力由彈簧決定，卡住時不會硬壓。
- 緩衝：link 上 spring 90（G-1408），buffer spring 94（G-4090）。
- 右止點：block 97 的調整螺絲，剛好讓最薄字模到達 box lift。

| 彈簧 | 外徑 | 長 | 線徑 | 圈數 |
|---|---|---|---|---|
| B-75 rider spring | 13/16" | 3 27/32" | .135" | 15 |
| G-1408 link spring | 15/32" | 4 3/4" | .044" | 46 |

- Model 31 的 slide 總成為 G-1590（31、32）或 G-4112（5、31、32）；slide guide G-241（30 em）、G-2865（42 em）。
- **行程數值查不到**（LMP17 p.244–249、C51 p.278–281）。

---

## G. 分類器

### G1. 總成（C51 p.304–305）
- Model 31：G-2381（30 em）、G-2863（42 em）。
- [看圖，把握高] 前視時：左端為 shifter slide guide 與入口，中段為上下兩支前螺桿，右端為齒輪、V 形雙槽 pulley、離合器、滾花手輪。長橫樑在上方貫穿全長。

### G2. Distributor bar
- G-204（5、31）。[看圖，把握高] 圖示為一支長矩形截面 bar，下緣為帶齒的窄條，中段以虛線省略（C51 p.308）。
- 固定：螺絲 G-1584 3/8"-16×2 1/4"（31）；定位銷 F-463 3/16"×5/8"。
- **分段式**（LMP23 p.294，明指 Models 31、32）：[原文]「in sections, as on Models 27 and 28」。Model 27 為兩段、28 為三段，第一段含九個最常用字元（p.291–292）；**31 的段數沒有寫**。C51 p.308 的 G-204 圖看不出接縫。
- [看圖，把握高] 截面參考 LMP23 Fig.2-23（Model 28）：上方為直立窄矩形，下端收成 V 形尖，V 的兩斜面上有縱向齒；前視時各齒沿長度分段切除。
- **長度與截面尺寸查不到**（C51 p.304–311，LMP23）。
- 可用的寬度基準：partition locking rod I-628 長 **22 31/32"**（C51 p.335；5、31、32），是 channel entrance 跨 92 片 partition 的橫向長度；bar 的有效段應與此相當 [推算]。

### G3. 三支螺桿
- 前上 G-1881（總成 G-1947）、前下 G-1883、後 G-2029（總成 G-2030），均標 5–31。
- **排列**：兩支在 bar 前方上下疊置，一支在 bar 後方，後螺桿裝在可向上掀開的托架（G-205）上。
- **旋向** [看圖，把握中高]：
  - 後螺桿（C51 p.308；LMP19 Fig.1-19 機後視）螺紋可見面為「/」斜向，即**左旋**。
  - 前下螺桿（LMP19 Fig.1-19）可見面為「\」斜向，即**右旋**；前上螺桿（C51 p.310）同為右旋。
  - 前上與後螺桿以等大的齒輪 G-50 嚙合，轉向相反，旋向相反才能同向送料，與判讀一致。
- **螺距**：查不到 Model 31 的印刷值。LMP23 p.292（該句屬 Model 27 段落）與 HL（OCR 行 13013，未指機型）提到 two-pitch screws，舊書解釋為每吋兩牙（見第 9 節），即導程 ½"。
- [看圖＋推算，把握低] C51 p.308、310 上螺紋間距與外徑的比約為 1：2。若導程為 ½"，外徑約 1"。單頭螺紋。
- **軸心相對位置沒有數值**。
- **方向**：字模由入口（前視左端）移向離合器端（前視右端）。

### G4. 齒輪

| 零件 | 料號 | 齒數 |
|---|---|---|
| 前上螺桿大齒輪／後螺桿齒輪 | G-50 | 未印；[看圖，把握低] 約 24–28 |
| 前上螺桿小齒輪 | G-48 | 未印；[看圖，把握低] 約 24–30 |
| 前下螺桿齒輪 | G-1524 | 未印；約與 G-48 同大 |
| 離合軸小齒輪 | G-36 | 未印 |

- 傳動：離合軸小齒輪 G-36 同時驅動前上（G-48）與前下（G-1524）；前上經 G-50 帶動後螺桿 G-50（1：1）。三支同速 [推算，由等大齒輪與字模不傾斜的需求]。
- G-50 上有定時銷 G-179（.120"×9/16"）與缺齒，掀開後螺桿再合上時只能在一個位置嚙合。
- **轉速查不到。**

### G5. 分類器離合器（LMP19，Fig.1-19、2-19；C51 p.330–333）
- Pulley 1（G-2380）恆轉、空套在軸 4（G-3079）上。
- 皮革 washer 2（G-394）由 spring 3（G-32）經 flange 5（G-2001）壓上 pulley。
- **Spiral automatic**（p.267）：上前螺桿端固定 spiral 29（G-1526），下螺桿端固定 spiral 30（G-1525）。下螺桿齒輪鬆套，齒輪上的 pin 32 與 spiral 30 上的 pin 35 靠小拉簧 31（G-1527）貼住而同步。下螺桿被字模卡住時兩 pin 分開，兩 spiral 互咬鎖死，stop blocks 7、8（G-1547、G-1548）脫開，皮革離開 pulley。
- 重新啟動：把滾花 flange 13 稍微反轉解鎖，再往外拉，拉簧 16（I-1027，兩支）使 stop blocks 重新咬合。
- Channel entrance 打開時，配重 lever 20 的尖頭螺絲 22（G-429）推四凸面 cam collar 24，也會停機。
- 彈簧：

| 彈簧 | 外徑 | 長 | 線徑 | 圈數 |
|---|---|---|---|---|
| G-32 flange spring | 5/8" | 1 13/16" | .049" | 10 |
| G-58 lever actuating | 11/32" | 1" | .024" | 8 |
| G-3592 balancing | 1/2" | 15/16" | .063" | 3½ |
| I-1027 clutch（拉） | 1/4" | .896" | .032" | — |
| G-1527 automatic（拉） | .172" | 5/8" | .024" | — |

- 皮革 washer G-394：內徑 1½"、外徑 3⅛"、厚 1/8"（C51 p.409 Table 28；高解析核對，外徑分數的分母略模糊，把握高）。**可作為離合器與 pulley 的比例尺**。
- G-1548 機型欄印「5·29·30」，31 的左側 stop 是否另有料號未確認。

### G6. Distributor box 與 matrix lift（C51 p.282–287）
- Model 31 box：G-3645（small assembler star）。32 為 G-3316。
- Lift cam G-2042 位於**後螺桿的入口端**，與後螺桿同轉，每轉提一個字模 [推算：同軸]。
- 鏈：cam G-2042 → roll G-101 → cam lever G-435 → lift lever G-96 → matrix lift G-3192。壓簧 G-98：外徑 7/32"、長 11/16"、線徑 .016"、13 圈。
- Bar point G-2413（31）；bar 總成 G-2415。
- Lift 行程**沒有印**。可用的間隙：
  - 最高點時字模耳高過 rail 約 1/32"–1/16"（HL，OCR 行 13140 起）
  - 字模離開 rail 前，與前方螺紋邊緣留 .025"（HL，OCR）
  - bar point 與 rail 的間距略大於 .028"（GM4，OCR）

### G7. Channel entrance（C51 p.334–339，Models 5-31-32）
- 總成：I-3277、I-6167（31），序號 53875 起為 I-6736（5、31）。
- **Partition 編號 1–92**（C51 p.339）：

| 編號 | 形式 | 料號（31、32） |
|---|---|---|
| 1–14、19–29、34–60 | crimped（末端壓摺） | I-3271／I-6164／I-6731 |
| 15、16（後版加 17、18） | lug, assembled | I-5986／I-6176／I-6734 |
| 30–33、61–92 | lug（平片） | I-3272／I-6165／I-6732 |

- 編號連續，共 92 片 [推算]。
- [看圖，把握高] 片形：上端向前斜、有一鉸孔凸耳；前緣凹弧、後緣凸弧；後緣有兩個勾形耳卡入 partition plate；下端收窄並折向。整體像彎向前下方的 S 形（C51 p.338）。
- 零件：partition plate I-3274（31、32）或 I-6162、locking strip I-3270 或 I-6161、frame I-3275、locking bar I-680、locking rod I-628（22 31/32"）、matrix guard I-3273／I-6730。
- 彈簧 I-1173（5、31）：外徑 7/16"、長 3½"、線徑 .063"。
- **目錄自相矛盾**：I-6161、I-6162 在 p.335 只標 5，p.339 標 5·31·32；p.334 註「from serial no. 53436」。
- 字模底離 partition 頂約 **.043"**（GM4，OCR 行 624）。
- **字模庫上緣與 partition 下端的距離查不到**；只說 partitions 要與 channel 對齊，frame 兩端各有調整螺絲（GM4 行 833 起）。
- LMP23：Model 31 最多 4 個主字模庫，One-Turn Shift 每換一庫轉一整圈。

---

## 8. 查不到清單

| 項目 | 找過的頁 |
|---|---|
| 凸輪外徑、寬度、輪廓角度 | LMP22 全章；C52 印刷 136–137、140–143 |
| 各 cam roll 直徑 | LMP17、22；C51 264–265、272–273；C52 136–143 |
| Second elevator 臂長、擺角、bar 長 | LMP17；C51 272–277 |
| Transfer lever、spaceband lever 臂長 | LMP17；C51 264–267 |
| Shifter 行程 | LMP17 p.244–249；C51 278–281 |
| Distributor bar 長度與截面 | C51 304–311；LMP23 |
| 螺桿直徑、螺距、軸距 | C51 308–311；LMP19、23 |
| 分類器轉速、齒輪齒數 | LMP19、21；C51 308–311、330–333；C52 132–135 |
| Matrix lift 行程 | C51 282–287；GM4 OCR；HL OCR |
| 字模庫上緣相對高度 | C51 334–339；GM4 OCR；LMP23 |
| 馬達馬力、geared motor 轉速 | LMP21；C52 144–147（圖頁 146 未看）；C51 Pt1／Pt2、C52 OCR grep「horse／H.P.」無結果 |
| 彈簧 C-4、B-79 尺寸 | 四張彈簧表都沒有列：C52 162（Table 24）、163（Table 26）；C51 410（Table 29）、411（Table 30） |

Distributor box、matrix lift 等可能在 LMP18 或 20 有更多數值；那兩章由 coordinator 閱讀，本檔未引用。

## 9. 清單外來源（只有 OCR，未核對影像）

| 資料 | 內容 | 適用 |
|---|---|---|
| Swan《Linotype Mechanism》（`linotypemechanis00swan`） | 舊螺桿每吋 4 牙，新螺桿 [原文]「two threads to the inch」 | 早期 Models 1–19，**非 31** |
| 同上 | driving pulley 直徑 14½"；需 ¼ hp，馬達應略大；小齒輪 11 轉對大齒輪 1 轉 | 同上 |
| Gutenberg 49667 | driving pulley 14½"，約 62 rpm、不超過 66；需略少於 ¼ hp，建議 ½ hp | 早期機型 |
| HL 1958 | driving wheels 74 rpm；舊機建議 68 rpm | 行 13591 一帶，機型混合 |
| Erection Procedure, Model 31 | 平面圖尺寸 A 81"、B 62"、高 79"；字母位置須看圖。提到 Emerson Geared Motor，未給馬力 | **Model 31** |
| Weights for Export | 有 Model 31 分件重量與木箱外形，但 OCR 欄位錯亂，無法確認哪一列是 distributor，未引用數值 | Model 31 |

14½" 是最合理的離合鼓外徑候選值，但**沒有 Model 31 的直接證據**。

## 10. 目錄內的矛盾與可疑印刷
- C-1501：2 7/32"（p.137）對 27/32"（p.143）。
- B-3：1/2"-12×25/32"（C51 p.273），與圖中長螺栓不符。
- D-131：同一料號印 3/8"-18 與 3/8"-16（C51 p.339）；-16 較合理。
- V-belt 9 行／分的 4.200" 大於 10 行的 4.000"（C52 p.150–153）。
- I-6161、I-6162 的機型欄前後不一（C51 p.335、339）。
- G-1548 的機型欄為 5·29·30（C51 p.330–333）。

**關於 `parts_05.csv`**：目錄沒有數量欄，`qty` 是依圖面與 LMP 說明推定，不確定者留空。`models` 寫「見頁面機型欄」者，是頁面有列但抽取時沒有逐列抄下機型。彈簧欄 A＝外徑、B＝長度、C＝線徑。

## 11. 建議親自看的頁
1. `LMP-chapter17.pdf` PDF 9（印刷 240，Fig.9-17）：transfer 全部連桿與凸輪立體圖。
2. `LMP-chapter22.pdf` PDF 2（印刷 287，Fig.1-22）：十凸輪立體圖。
3. `LMP-chapter21.pdf` PDF 2（印刷 277，Fig.1-21）：離合器剖視，可按比例量。
4. C51 Pt2 PDF 71（印刷 304）：Model 31 分類器前視；PDF 72 為後視。
5. C51 Pt2 PDF 75、77（印刷 308、310）：bar、螺桿、齒輪。
6. C51 Pt2 PDF 105（印刷 338）：partition 片形。
7. C52 PDF 146、160（印刷 128、142）：傳動軸、齒段、pawls。
