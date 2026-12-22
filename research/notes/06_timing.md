# 06 主凸輪軸時序證據（timing.csv 用）

整理日期：2026-12-22

## 0. 結論與約定

**沒有找到任何直接列出凸輪角度的時序表或時序圖。** 能用的是三類間接證據：

1. Intertype 1929 年手冊 Figs. 170–175：六張正側視圖，分別畫出六個停機位置，其中 Fig. 170 明寫為 normal position。內文並寫明凸輪轉了「one-half」與「approximately three-quarters」。這是唯一能把 0° 定下來的來源，但**機型是 Intertype，不是 Linotype**。
2. Mergenthaler《General Maintenance Part III》p.17：mold cam 正視輪廓圖，附旋轉方向。相對角度可量；但它畫在調整點，不在 normal，換成絕對角度要靠推算。
3. Intertype Figs. 168、169 等透視圖：只能粗估。

**角度約定**：θ = 0° 為主軸停在正常位置、離合器分離；正常運轉方向為正。

**旋轉方向**（與視角無關的說法：凸輪**上緣朝機器正面移動**）

| 觀看位置 | 機器正面在圖的 | 旋轉方向 | 出處 |
|---|---|---|---|
| 機器左側（操作者左手邊） | 右 | 順時針 | Intertype p.352、p.356 內文 `[原文]` "clockwise direction"，圖為 Figs. 170–175 |
| 機器右側（馬達側） | 左 | 逆時針 | GM III p.17 圖上箭頭 "Direction of Rotation" |

**標記**：`[原文]` 逐字、`[轉述]` 改寫、`[看圖]` 由圖判讀、`[推算]` 由其他數字算出。適用範圍標為〔Intertype〕〔Linotype 通用〕〔Model 31〕。

**凸輪編號不要跨書引用**：Legros & Grant 說有 9 個凸輪、從左數；Swank & Means 與 Intertype 說有 10 個、從右數（人站在機器背後）。本筆記一律用功能名稱。

### 來源簡稱與檔案

根目錄 `research/raw/`。「葉 n」是 archive.org 的影像序號（從 0 起算），不是印刷頁碼。

| 簡稱 | 內容 | 本機檔案 |
|---|---|---|
| INT | *Intertype: Its Function…*，1929 | OCR：`archive/intertypeitsfunc00sincrich/`；頁面影像：`web/timing-ia/intertypeitsfunc00sincrich/nXXX.jpg` |
| GM3／GM4 | *Linotype General Maintenance* Part III／IV | `archive/LinotypeGeneralMaintenancePartIII/`、`…PartIV/` |
| FIN | *Linotype Finishing Procedure* | `archive/LinotypeFinishingProcedure/`（引用處僅 OCR，未核對影像） |
| C52 | Linotype Parts Catalog No. 52 | 影像：`web/timing-ia/LinotypePartsCatalogNo52CastingAndDrivingMechanisms/` |
| C56 | Accessories and Supplies Catalog 56 | 影像：`web/timing-ia/linotype-accessories-and-supplies-catalog-56/` |
| TTS | *Linotype Handbook for Teletypesetter Operation*，1951 | `web/timing-ia/LinotypeHandbookForTeletypesetterOperation1951/` |
| L&G | Legros & Grant, *Typographical Printing-Surfaces*，1916 | `web/timing-ia/typographicalprintingsurfaces…1916crop/` |
| SW | Swank & Means, *Linotype Mechanism* | `archive/linotypemechanis00swan/`（OCR） |
| SV47 | *Grundregler för betjäning och vård av sättmaskinen Linotype*，1947（瑞典文） | `web/timing-ia/grundregler…1947/` |
| HL | Harding & Loomis，1958 | `archive/HardingLoomisLinecastingOperatorMachinist1958/`（OCR） |

---

## A. 角度／時間證據

### A1. 文字直接提到的轉動量

| # | 內容 | 適用 | 出處 |
|---|---|---|---|
| A1-1 | 鑄字位置：`[原文]` "the cam 2 has made one-half a revolution"（cam 2 為 first elevator cam）。此時 pot 可能仍鎖著，也可能剛退開 | Intertype | INT p.355，Fig. 172（影像 n376，已核對） |
| A1-2 | 移送兼推出位置：`[原文]` "approximately three-quarters of a revolution"；first elevator 已升到移送位置、second elevator 已降到 transfer channel | Intertype | INT p.358 內文，Fig. 174 在 p.359（內文僅 OCR） |
| A1-3 | 主凸輪每鑄一行轉一圈 | 通用 | INT p.330；US638868（僅見搜尋摘要，未開原文） |
| A1-4 | 模盤由短齒弧轉 1/4 圈、長齒弧轉 3/4 圈（這是**模盤**角度，不是主軸角度） | Linotype 通用、Intertype | GM4 p.34–35（OCR）；INT p.329 Fig. 168；SW p.96 |
| A1-5 | mold cam roll 在第二片 shoe 上時，pump lever roll 離它的下落曲線約 25 mm，pot 正要第二次前進 | Linotype 通用 | SV47，Plansch 19b 說明（葉 78，OCR） |

⚠ Gutenberg 49667 的 "cam D has made one-half revolution"（p.57）說的是**鍵盤凸輪**，與主軸無關。

### A2. Intertype 六個停機位置的主軸角度 `[看圖]`

做法：以 first elevator cam 大凸瓣的兩個角 A、B 為記號，量它們相對軸心的方位角，再與 Fig. 170 相減。兩個角各算一次，可互相檢查。

| 圖 | 印刷頁／影像 | 圖說的狀態 | 由 A 算 | 由 B 算 | θ 採用值 |
|---|---|---|---|---|---|
| 170 | p.351／n372 | normal position | 0 | 0 | **0°**（定義） |
| 171 | p.353／n374 | 剛起動；first elevator 已下降，模盤尚未完全前進 | 29.4 | 32.2 | **約 31°** |
| 172 | p.355／n376 | casting position | 174.4 | 175.5 | **約 175°**（文字：半圈） |
| 173 | p.357／n378 | 移送位置，但 second elevator 被擋住沒下來 | 254.0 | 258.4 | **約 256°** |
| 174 | p.359／n380 | 移送與推出位置 | 281.4 | 285.4 | **約 283°**（文字：約四分之三圈） |
| 175 | p.361／n382 | 推出與 normal 之間；ejector lever 仍在前端，即將被拉回 | 332.3 | 334.7 | **約 333°** |

圖面彼此的角度差：把握高（A、B 相差 5° 以內）。各圖畫的是停機當下的姿態，不等於動作的起點或終點。

---

## B. 凸輪輪廓圖與量測

像素座標是目視讀取，沒有用量測軟體；從動件一律當成徑向移動處理，未修正滾子半徑與擺臂弧線。因此誤差估 **±10°**（正側視圖）或 **±15–20°**（透視圖）。

### B1. 有哪些圖

| 圖 | 檔案／頁次 | 視角 | 能否量角度 |
|---|---|---|---|
| INT Figs. 170–175 | `web/timing-ia/intertypeitsfunc00sincrich/n372, 374, 376, 378, 380, 382.jpg`；局部放大 `web/timing-ia/crops/fig170_cam.jpg`、`fig171_cam.jpg`、`fig172_cam.jpg`、`fig175_cam.jpg` | 左側正視，無比例尺 | **可以**，且 0° 有文字依據 |
| GM3 p.17 mold cam | GM3 PDF 第 19 頁；SV47 Plansch 19b 為同一張圖（n77.jpg，放大 `crops/plansch19b_moldcam.jpg`） | 右側正視，有中心線與旋轉箭頭，無比例尺 | **可以**，但只有相對角度 |
| INT Fig. 168 mold turning／vise closing cam | p.329／n350，放大 `crops/fig168_cam.jpg` | 右側斜視 | 粗估；未說明畫在哪個位置 |
| INT Fig. 169 pot／pump cam | p.331／n352，放大 `crops/fig169_cam.jpg` | 右側斜視 | 粗估；未說明畫在哪個位置 |
| INT Fig. 117 second elevator cam | p.243／n264 | 左側斜視，second elevator 坐在 transfer channel 上 | 只能佐證凹谷位置 |
| INT Fig. 37 delivery／transfer cam | p.78／n99 | 斜視 | 未量，透視太強 |
| INT Fig. 167 | p.327／n348 | 斜視 | 不可量，只看排列 |
| **C52 p.136 Cams, Assembled (30 Em)** | n153.jpg | 斜視、多處剖開 | 不可量角度；但這是 **Model 31 實際使用的凸輪組**，造形以它為準 |

### B2. First elevator cam（INT Fig. 170）〔Intertype〕`[看圖]`

滾子在軸心後方，方位角 177°（圖面右方為 0°、逆時針為正）。換算：θ = 輪廓點方位角 − 177°。半徑為放大圖像素，只供比較。

| θ | 半徑 | 判讀 | 把握 |
|---|---|---|---|
| 0–3 | 約 450 | 正常高度 | 高 |
| 3 → 約 22–30 | 450 → 298 | 下降到 vise cap | 中高；Fig. 171（31°）已在下方 |
| 30 → 約 69 | 約 297 | 停留（最低） | 中高 |
| 約 69 → 76 | 297 → 314 | 輪廓有小台階，微升，判讀為壓緊 matrix 對齊 | 中 |
| 76 → 約 170–190 | 約 310 → 290 | 維持對齊，末段漸退 | 中低；軸心讀取誤差會影響 |
| 約 193 → 248 | 296 → 741 | 上升到移送位置（約 219° 時 432、約 233° 時 604） | 中高 |
| 248 → 297 | 約 740 | **最高點停留**，移送在此區間 | 高 |
| 297 → 約 315 | 738 → 473 | 下降 | 中高 |
| 315 → 360 | 473 → 450 | 緩降回正常高度 | 中；Fig. 175（333°）內文說略高於 normal，相符 |

### B3. Second elevator cam（INT Figs. 170、172–174）〔Intertype〕`[看圖]`

滾子方位角約 145°。外圈大半徑對應 second elevator 在上方（distributor）。

| θ | 判讀 | 把握 |
|---|---|---|
| 0 → 約 207 | 在上方停留 | 中高 |
| 約 207 → 235 | 下降 | 中 |
| 約 235 → 302 | 在 transfer channel 停留 | 中 |
| 約 302 → 328 | 上升 | 中 |
| 328 → 360 | 回到上方 | 中 |

各圖分別換算的結果：

| 輪廓段 | Fig. 170 | Fig. 172 | Fig. 173 | Fig. 174 |
|---|---|---|---|---|
| 下降邊的外緣（起點） | 207 | 被桿件遮住 | 214 | 211 |
| 下降邊的內側（終點） | 被 first elevator cam 遮住 | 被遮住 | 233 | 235 |
| 上升段 | 302 → 328 | 300 → 322 | — | — |

⚠ Model 31 的這個凸輪與別的機型不同件：C52 p.137 把 "Justification and second elevator cam" 依機型分列，C-1886 與 C-1895（後者原文漏印 elevator）標為 5, 31, 32。不能假設行程曲線與 Intertype 一樣。

### B4. Mold cam（GM3 p.17）〔Linotype 通用；零件適用 Model 31〕

**適用性**：FIN 在 "All Models" 標題下把第二片 shoe 寫為 C-1651（OCR）。C52 p.137 適用 Models 5–36，列有 C-1560 mold cam shoe, large 與 C-1651 mold cam shoe, small，未限定機型（影像已核對）。

圖中 mold cam roll 停在第二片 shoe 上（調整點 83），**不是 normal**。令這一刻的主軸角為 **c**。滾子在圖左（180°），逆時針旋轉，經過量 Δ = 180° − 輪廓點方位角。內圈半徑大表示滾子與模盤朝正面推。

| 相對 c 的角度 | 判讀 `[看圖]` | 把握 |
|---|---|---|
| −91 → 約 −74 | 模盤第一次前進（−74 為第一片 shoe 中心） | 中高 |
| −74 → +64 | 停在前方，涵蓋齊行與鑄字；0 為第二片 shoe | 高 |
| +64 → +73 | 後退 | 高 |
| +73 → +144 | **停在後方，僅約 71°**；3/4 轉必須在此完成 | 高 |
| +144 → +155 | 第二次前進（推出位置） | 高 |
| +155 → +222 | 停在前方，推出鉛條 | 高 |
| +222 → +230 | 後退 | 高 |
| +230 → +269 | 停在後方，跨過 normal；1/4 轉在此區間的尾段 | 高 |

**c 的估計 `[推算]`，跨廠牌（Linotype 輪廓配 Intertype 零點），非實測：採 c ≈ 120°，合理範圍 110–128°。** 依據：

- 下限：FIN 7(B)、HL p.124–125（OCR，頁界不確定）與 SV47 都說 c 是「pot 第二次前進之前」，所以 c 晚於 pot 第一次壓緊。
- 上限：L&G p.428 的順序是鑄字後 pot 與模盤先退，first elevator 才帶行上升。B2 的上升起點約 193°，模盤後退起點為 c + 64，故 c 不宜大於約 128°。
- 檢查一：Fig. 171（31°）內文說模盤尚未完全前進。c = 120° 時第一次前進為 29–46°，相符。
- 檢查二：Fig. 174（283°）為推出位置。c = 120° 時模盤第二次在前方為 275–342°，相符。
- 檢查三：Fig. 175（333°）ejector 仍在前端，模盤尚未退回，相符。

### B5. Mold turning cam 與 vise closing cam（INT Fig. 168）〔Intertype〕`[看圖]` 把握低

圖未說明畫在哪個位置。以下是「從圖示位置起再轉多少度」，只有在圖示位置恰為 normal 時才等於 θ。

| 項目 | 從圖示位置起 | 說明 |
|---|---|---|
| 短齒弧末端離開 pinion | 約 +29 | 前端被 pinion 遮住，起點讀不到 |
| 長齒弧嚙合 | 約 +188 → +259 | 弧長約 71° |
| vise closing cam 第一個低谷 | 約 +31 → +70 | 彈簧推桿上升，第一次齊行／夾緊 |
| 兩谷間高點 | 約 +91 | 桿被壓下 |
| 第二個低谷 | 約 +108 → +149 | 第二次齊行 |
| 回到高位 | 約 +160 | 鬆開 |

- **長齒弧的 71° 與 B4 獨立量得的後方停留 71° 相同**，這是兩份來源之間最強的互證。
- **硬約束**：短、長齒弧驅動同一個 pinion，分別使模盤轉 1/4 與 3/4 圈，所以嚙合弧長比應接近 1:3；長弧 71° 則短弧約 24° `[推算]`。
- 若 c = 120°，由 B4 得長齒弧為 193–264°，與本圖的 188–259° 相差 5°，表示圖示位置很可能接近 normal，但沒有文字證實。
- Justification cam（第一齊行桿）的輪廓沒有可量的圖。

### B6. Pot cam 與 pump cam（INT Fig. 169）〔Intertype〕`[看圖]` 把握低

同樣未說明圖示位置。

| 項目 | 從圖示位置起 |
|---|---|
| 短 shoe（第一次壓緊）起點 → 最高點 | 約 +69 → +90，之後立即放鬆 |
| 長 shoe（第二次鎖緊） | 約 +129 → +182 |
| pump cam 的下落邊緣 | 約 +114 |
| pump cam 重新升高 | 約 +171 |

⚠ 直接讀圖會得到 pump 比長 shoe **早約 15° 下落，與文字矛盾**：INT p.331 說長 shoe 先鎖緊，pump 才下降。兩個凸輪不在同一平面，這個 15° 應視為透視誤差的下限。**以文字順序為準**，pump 下落放在長 shoe 接觸之後。

---

## C. 週期總時間與轉速

| 項目 | 數值 | 適用 | 出處 |
|---|---|---|---|
| 出廠標準鑄字速度 | 約 **6⅓ 行／分**，驅動輪約 70 rpm | Linotype 通用 | C56 p.31（影像已核對） |
| 同上 | `[原文]` "normal factory speed of 6⅓ lines a minute" | 手動操作的 general-purpose Linotype | TTS p.43（影像已核對） |
| **驅動軸：凸輪軸減速比** | **11 : 1** | Linotype 通用 | C56 p.31（影像已核對） |
| 馬達轉速／馬達大齒輪 | 850 rpm／256 齒 | Emerson 架空馬達 | C56 p.31 |
| V-belt 可變速皮帶輪 | 7½–12 行／分 | 選配 | C56 p.34（影像已核對） |
| TTS 用 Model 8 | 7⅓ 行／分 | Model 8 | TTS p.15（影像已核對） |
| 裝 TTS 的一般機型 | 7–8 行／分 | general-purpose | TTS p.43 |
| Comet | 最高 12 行／分 | 僅 Comet | TTS p.43 |
| 主軸約 72 rpm、凸輪軸約 6.5 rpm | | 1916 年前的 Linotype | L&G p.429（影像已核對） |
| 主驅動輪約 62 rpm，不得超過 66 | | 早期 Linotype | Gutenberg 49667 p.12 |
| 主驅動輪約 68 rpm | | Intertype | INT p.325 前後（僅 OCR） |
| 正常 6⅔ cycles/min，某廠開到約 9 | | 未指明機型 | Alan Nankivell 貼文，briarpress.org/28925 |

**馬達小齒輪對照（C56 p.33，影像已核對）**

| 料號 | 齒數 | 行／分 |
|---|---|---|
| C-1234 | 19 | 5⅔ |
| C-1235 | 20 | 6 |
| C-1209 | 21 | 6⅓ |
| C-1189 | 22 | 6⅔ |
| C-1986 | 23 | 7 |
| C-1304 | 24 | 7⅓ |
| C-2064 | 25 | 7½ |
| C-1264 | 26 | 7¾ |
| C-1497 | 28 | 8½ |

**換算 `[推算]`**：850 × 21 ÷ (256 × 11) = 6.34 rpm，**一圈約 9.47 秒，1° 約 26.3 ms**。7 行／分時約 8.57 秒。

- **Model 31 專屬速度：查不到。** 目前只能套用上面的通用值。
- **不要拿 Comet 的凸輪當參考**：TTS p.42 說高速化需要新的凸輪輪廓與新的時序（僅 OCR）。

---

## D. 動作先後與重疊

主幹取自 L&G p.427–428〔Linotype，1916〕，其餘出處另列。

1. Delivery slide 把行送進 first elevator，離合器接合。（INT p.350–352）
2. **同時**：first elevator 下降、模盤轉 1/4 圈到鑄字位置。（L&G p.427–428）
3. First elevator 落在 vise cap **之後**，模盤才完成前進；若沒坐到底，vise automatic 會停機。（INT p.352）
4. 模盤前進，套住 matrix 凸耳，但不完全貼緊。（L&G p.428）
5. Vise closing lever 上升，接著第一 justification lever 上升，做**第一次齊行**。（L&G p.428）
6. 期間 delivery carriage 退回。（L&G p.428）
7. 兩桿下降，解除行端壓力。（L&G p.428）
8. First elevator **微升**，使 matrix 沿模邊對齊。（L&G p.428；INT p.326）
9. **Pot 第一次前進**，壓平字面後略退。（L&G p.428；INT p.331）
   → pot 第一次前進位於兩次齊行**之間**。
10. 此時 mold cam roll 到第二片 shoe，模面與 vise jaw 間隙 `.003"`–`.005"`。（GM3 p.16，僅 OCR）
11. 兩支 justification lever 同時上升，做**第二次齊行**。（L&G p.428）
12. **Pot 第二次前進**並鎖緊。（L&G p.428；INT p.331）
13. Plunger 下降，鑄字。鎖緊必須先於下降。（INT p.331）
14. Plunger 回升：
    - L&G p.428 說 plunger 回升後 pot 才退。
    - linotype.org 維修頁說 pump cam 在 pot 與模**分離時**開始抬 plunger。
    - 兩者有出入，差異只在 pot 退開的前後，Blender 可讓兩者重疊。
15. 對齊壓力解除，justification 與 vise lever 復位，pot 與模盤後退。（L&G p.428）
16. 之後有兩組動作**並行**：
    - **模盤組**：轉 3/4 圈並經過背刀修整 → 第二次前進到定位銷 → ejector 推出鉛條 → delivery／transfer cam 上的凸耳拉回 ejector → 模盤後退。（L&G p.428；SW p.97–98）
    - **Matrix 組**：first elevator 上升，second elevator 下降，在 transfer channel 會合。（L&G p.428）
17. First elevator 到頂、second elevator 坐定**之後**，transfer slide 才能動；否則 safety pawl 使離合器脫開。（INT p.356–357、p.360）
18. 移送與推出**大致同時**。（INT p.358–359 Fig. 174）
19. Transfer 稍退，兩個 elevator 復位；transfer 再前進，把 spaceband 收回。（L&G p.428）
20. Distributor shifter 先外移，等 second elevator 到位後把 matrix 推進 distributor box。（INT p.326；L&G p.428–429）
21. Automatic stopping pawl 使離合器脫開，停在 normal。（INT p.328–330）

---

## D2. timing.csv 草案 `[推算]`

**這是綜合建議，不是文獻數據。** 匯入時每列都應標為估計值。c 取 120°。

依據欄含 B5、B6 的列，是**假設 Figs. 168、169 畫在 normal** 才成立；書中沒有這樣寫。支持這個假設的只有相互吻合：長齒弧與 B4 相差 5°，長 shoe 結束於約 182°，接近模盤後退起點 184° 與 Fig. 172 的 175°。

| 動作 | 起 | 止 | 依據 | 把握 |
|---|---|---|---|---|
| First elevator 下降 | 3 | 25 | B2 | 中高 |
| 模盤 1/4 轉 | 約 4 | 28 | B4＋B5（1:3 約束） | 中低 |
| 模盤第一次前進 | 29 | 46 | B4 | 中 |
| 第一次齊行（含夾緊） | 35 | 68 | B5 | 低 |
| First elevator 微升對齊 | 69 | 76 | B2 | 中 |
| Pot 第一次壓緊再放鬆 | 72 | 95 | B6 | 低 |
| 第二次齊行 | 108 | 150 | B5 | 低 |
| Mold cam roll 在第二片 shoe | 120 | — | B4 的 c | 中低 |
| Pot 第二次鎖緊 | 128 | 183 | B6 | 低 |
| Pump 下降（鑄字） | 約 133 | 約 145 | A1-5＋B6＋順序約束；終點無證據 | 低 |
| Pump 回升 | 約 175 | 查不到 | B6、linotype.org | 低 |
| 模盤第一次後退 | 184 | 193 | B4 | 中 |
| 模盤 3/4 轉 | 193 | 264 | B4＋B5 | 中 |
| First elevator 上升 | 193 | 248 | B2 | 中高 |
| Second elevator 下降 | 207 | 235 | B3 | 中 |
| 移送可用區間（兩 elevator 都到位） | 248 | 297 | B2 ∩ B3 | 中高 |
| 模盤第二次前進 | 264 | 275 | B4 | 中 |
| 推出可用區間（模盤在前） | 275 | 342 | B4 | 中 |
| First elevator 下降回正常 | 297 | 315（緩降至 360） | B2 | 中高 |
| Second elevator 上升 | 302 | 328 | B3 | 中 |
| 模盤第二次後退 | 342 | 350 | B4 | 中 |

若調整 c，所有 B4 項目須**一起平移**。

**查不到角度的動作**：transfer slide 與 spaceband 回收的實際起訖、ejector 起點與拉回點、delivery slide 退回、distributor shifter、pump 觸底與回升終點、第一 justification lever 的單獨曲線。

---

## E. 搜尋紀錄（全部於 2026-12-22 執行）

### E1. WebSearch 查詢

| # | 查詢字串 | 結果 |
|---|---|---|
| 1 | `linotype cam timing chart degrees main cam shaft` | 無角度資料 |
| 2 | `linotype main cam diagram first elevator cam vise closing cam justification cam contour patent` | 得數件專利；無時序圖 |
| 3 | `linotype machine cycle timing cam shaft revolution seconds per line "lines per minute" Model 31 cam speed` | 得 briarpress 28925（6⅔ cycles/min） |
| 4 | `"linotype" patent "timing diagram" OR "timing chart" main cam shaft "degrees" first elevator casting pump plunger line casting machine`（extended） | 無時序圖。US838064 的 45° 是齊行機構小凸輪，不是主軸 |
| 5 | `circuitousroot linotype main cams cam shaft contour drawing Mergenthaler cams timing` | 只有 Barth／Thompson 鑄字機的凸輪文章，不適用 |
| 6 | `metaltype linotype main cams timing sequence cam number justification casting ejecting revolution of cams` | 得 metaltype 的 Intertype1929.pdf |
| 7 | `Legros Grant "Typographical Printing-Surfaces" linotype cams diagram "time" cam-shaft revolution diagram of motions` | 搜尋無圖；改由 archive.org 全文取得順序與轉速 |
| 8 | `Linotype Setzmaschine Exzenter Kurvendiagramm Hauptwelle Grad Arbeitsdiagramm Gießvorgang Umdrehung` | 無；只提示兩本德文書名（見 E5） |
| 9 | `Intertype OR Linotype patent slug casting machine "degrees" main cam shaft rotation high speed cam "first elevator" "pump" dwell "of the machine cycle" 1950s` | 無 |
| 10 | `linotype.org OR metaltype.co.uk forum linotype cam "degrees" OR "timing diagram" machine cycle main cams 3D model animation simulation` | 無 |
| 11 | `"Linotype" "Model 31" "lines per minute" Blue Streak speed 6 1/2 7 lines cam shaft revolutions` | 無 Model 31 專屬速度 |
| 12 | `Linotype mold turning cam segment teeth "mold disk" three-quarter turn patent cam "revolution of the main shaft" "one hundred and eighty degrees" slug machine water-cooled high speed Comet cam` | 無主軸角度；US638868 僅見摘要 |
| 13 | `site:circuitousroot.com linotype cams "timing" OR "cam" linecaster technical reference library` | 無專頁；得 linotype.org 維修頁 |
| 14 | `Intertype high speed "Monarch" OR "Comet" linecasting machine patent main cams contours cycle "degrees of rotation" justification casting ejecting lines per minute` | 無 |

### E2. 直接讀取的網站

| 網址 | 結果 |
|---|---|
| linotype.org/OnLineDocs/Miscellaneous/maint.html | 讀取成功（工具摘要）；無角度，有 pump 抬升時機 |
| www.briarpress.org/28925 | 讀取成功；有週期速度 |
| circuitousroot.com/…/compline/technology/index.html | 讀取成功；無凸輪資料。同站 compline/index.html 用 curl 回 406，未再嘗試 |
| metaltype.co.uk | 首頁可連線但未逐頁查；`downloads.shtml` 回 404；`Intertype1929.pdf` 只確認存在，未下載 |
| www.linotype.org | 只確認首頁可連線 |

### E3. 專利（Google Patents HTML，存於 `web/timing-patents/`）

下載 8 件：US436532、US734746、US816841、US838064、US1107399、US2112177、US2683525、US2846055。只對 OCR 文字搜尋 `degrees`、`°`、`per minute`、`seconds`、`revolution of the main/cam`，**沒有查到主軸時序角度。**

- **附圖一張都沒看**，不能據此說專利圖裡沒有凸輪輪廓。
- US734746（Poe & Scharf，1903-07-28）的說明書提到 Figs. 25、26 是兩個主要凸輪的側視圖。讀 PDF 第 10–13 頁說明書後排除：該機的排行器水平旋轉、模具裝在搖臂上，與 Model 31 架構不同。
- US2846055 的 Figs. 7–13 是另外加裝的控制用 cam shaft unit，不是主凸輪（依說明書文字判斷）。

### E4. archive.org 與本機全文

- archive.org 以 `linotype AND mediatype:texts` 查詢，看前 200 筆標題，挑出下列文件下載 OCR。
- 對 OCR 搜尋 degree、rpm、lines per minute、quarter／half turn、timing、dwell 等字：
  - 有用：L&G、TTS、SV47。
  - 只搜關鍵字、未見時序角度：Thompson *Mechanism of the Linotype*（gri_33125000139739）、瑞典文 1918 年手冊、Model 8 安裝說明、Star Quadder 兩冊、TTS 小冊、TTS perforator 手冊。
  - Hydraquadder 手冊（_20260921）查詢時沒找到 OCR 檔，未讀。
  - *The Linotype Line*（1949，MLCTheLinotypeLine1949）全文搜尋 minute 與 speed，沒有任何每分鐘行數。
- 本機 `archive/`、`gutenberg/` 的 OCR 與 HTML 也做了同樣的關鍵字搜尋。HL 只有實務轉速，例如曾開到每分鐘 10 行（OCR 第 1472 行附近）。
- `lmp/`：依交辦說明只有順序、沒有角度，本次**未重讀**。

### E5. 值得再查

- 專利附圖：尚未看過任何一張，可從 US436532 與 US2683525 開始。
- 德文書：Käuffert《Setzmaschinenkunde》(1964)、Moll《Das Setzmaschinenbuch》(1960)；僅由搜尋摘要得知書名，內容未確認。
- 實機量測或影片逐格：以 11:1 減速比，驅動輪轉一圈等於主軸 32.7°，可作為現場量角的刻度。
