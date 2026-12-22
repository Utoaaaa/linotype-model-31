# 04 鑄造段：第一升降臂、夾口與齊行、鑄模、熔鉛鍋、推出、修刀、鉛條盤

標示：`[原文]` 逐字短引、`[轉述]` 改寫、`[看圖]` 由圖判讀（附把握程度）、`[推算]` 由資料推得。尺寸照原文，公制為換算。

## 0. 來源與可信度

| 簡稱 | 檔案（research/raw/ 之下） | 適用機型 | 核對方式 |
|---|---|---|---|
| LMP ch10–16、22 | lmp/LMP-chapterNN.pdf | 通用手冊，未單指 Model 31 | 頁面影像 |
| Cat.52 | archive/LinotypePartsCatalogNo52CastingAndDrivingMechanisms/linotype-catalog-52-300dpi-jpgs_text.pdf | 5, 29–36，**含 31** | 有引用的頁都看過影像 |
| Harding | archive/HardingLoomisLinecastingOperatorMachinist1958/…_text.pdf | 通用；作者實測，**非原廠規格** | 標「影像」或「僅 OCR」 |
| GM III | archive/LinotypeGeneralMaintenancePartIII/ | 通用（1942） | 僅 OCR |
| Micro-Therm | archive/LinotypeMicroThermElectricPotManual/ | Comet type 電鍋，**未必等同 Model 31 的鍋** | 僅 OCR |
| Erection 31 | archive/ErectionProcedureForTheModel31BlueStreakLinotype/ | **Model 31** | 僅 OCR |
| Line 1949 | archive/MLCTheLinotypeLine1949/line1949_text.pdf | 各機型，p.[4] 為 Model 31 | 影像 |

頁碼換算：LMP PDF n＝印刷頁 ch10 107+n、ch11 122+n、ch12 132+n、ch13 151+n、ch14 212+n、ch15 218+n、ch16 225+n、ch22 285+n。Harding PDF＝印刷頁+22。Cat.52 的差值會變，見第 H 節。

未註明者一律指 30 em 機。`parts_04.csv` 的 qty：dimensions 欄有寫出處的才是資料所載，其餘填 1 是推定；互為替代的料號 qty 留空。

## A. 第一升降臂（凸輪 1）

**構造**
- jaw 裝在長鑄鐵 slide 頂端，slide 位於機器左前方，由四個 gib 導引垂直移動；gib 間隙約 .005"（0.13 mm）。右側兩個 gib 有 dowel，左側兩個可調。`[轉述]` LMP ch10 p.108、111，Fig.3-10。通用
- 傳動：凸輪 → auxiliary lever（帶 roller）→ 長 lever → link → slide。lever 樞軸在機器後方，與 ejector lever 共用一根軸（BB-150，30 em）。凸輪抬升，靠自重下降。`[轉述]` LMP ch10 p.108、111；Cat.52 p.5（PDF 15）
- jaw＝front jaw＋back jaw＋左端 separating block，右端開口。front jaw 用 key 與兩支 3/8" 螺絲固定；back jaw 右端由 vise cap 上的 support 撐住。`[轉述]` LMP ch10 p.108、119，Fig.5-10
- front jaw 厚 11/16"（.6875"，17.46 mm）。Harding p.124（PDF 146，影像）。通用
- back jaw 的 lip 有 .038" 與 .053" 兩種。Cat.52 p.3（PDF 13）
- jaw 長 30 picas。LMP ch10 p.119
- duplex rail 由 2 支 lever、2 個彈簧作用，升到 transfer 位置時由兩個 operating block 收回。左端 line stop 由 elevator transfer slide 的 finger 帶回右側。`[轉述]` LMP ch10 p.108

**Link**
- 孔心距 **8 1/2"**（215.9 mm）；端距上 3/4"、下 13/16"。LMP ch10 p.115 Fig.4-10。Harding（僅 OCR）的下端同為 13/16"
- 管內壓縮彈簧，可壓縮不可伸長。上 eyebolt 左牙、下 eyebolt 右牙，轉管即可調長。LMP ch10 p.110
- 彈簧 B-94：直徑 3/4"、長 5 3/8"、C .261（照印；若是線徑，21 圈就超過自由長，數字存疑）、21 圈。Cat.52 Table 24，p.162（PDF 180）

**行程**（LMP ch10 p.111–113，通用）

| 段 | 量 | 停止方式 |
|---|---|---|
| ① 下降到 vise cap | 約 **5"**（127 mm） | center screw 抵 vise cap；自重 |
| ② 對位上升 | **.010"**（0.25 mm） | matrix 下耳頂住鑄模溝槽；凸輪多出的量由 link 彈簧吸收 |
| ③ 上升到 transfer | 約 **13"**（330 mm） | slide 右下螺絲抵 vise frame |
| ④ 回 normal | `[推算]` 13−5＝約 8"（203 mm） | — |

- 無字模時 ② 會升約 5/16"。`[轉述]` LMP ch10 p.112
- 鑄字後凸輪有小凹陷釋放向上壓力，讓鑄模能退開。`[轉述]` LMP ch10 p.113

**調整**
- 下位：center screw（1/2"-12），由接觸轉回略小於 1/8 圈；45-pt display 用 .005"。LMP ch10 p.111–112
- 上位：slide stop adjusting screw，lower，BB-175，3/8"-16 x 1 1/2"。Cat.52 p.5（PDF 15）
- filling piece（flap）墊高 slide 改用 auxiliary 字位：7/32"／.218"；另有 .268"、.343"。LMP ch10 p.114–117；Cat.52 p.7（PDF 17）

**高度關係**：normal 位置時 jaw 軌略低於 delivery channel 的軌。降到底時 center screw 抵住 vise cap，matrix 下耳上方留 .010"；再上升 .010" 才與鑄模對齊。LMP ch10 p.111–112

**與夾口、鑄模的前後關係**：由後到前為鍋嘴 → 鑄模 → 字模（夾在左右 vise jaw 間）→ elevator jaw → vise cap。`[看圖]` LMP ch10 p.118 Fig.7-10、8-10（把握高）

查不到：lever 臂長、slide 長寬。找過 LMP ch10 全章、Cat.52 p.2–7。

## B. 夾口與齊行（凸輪 4、5）

**Vise frame**：兩腿加橋的鑄件，下端樞在 base 前方的軸上，**這根軸同時支撐鍋腿**。vise cap 以四支螺絲（3/8"-16 x 2 1/8"）固定。兩端 vise locking screw 鎖入 column 與 mold gear arm 上的 locking stud。可向前放倒，有兩個位置。`[轉述]` LMP ch11 p.123–124；Cat.52 p.11（PDF 21）；Erection 31（僅 OCR）。含 Model 31

**左右 jaw 與開度**
- 左 jaw（長）會動，決定行長；右 jaw（短）只微動，用來操作 pump stop。LMP ch11 p.125 Fig.2-11
- 行長：adjusting rod 圓槽每 **1/2 em** 一格，locking pin 落入定位。微調靠偏心 bushing 19（先鬆 clamp screw 20）。LMP ch11 p.125、132
- wedge：行下降前左 jaw 開度略大於行長；vise closing lever 上升，wedge spring 拉起 wedge，左 jaw 向右到定長。LMP ch11 p.126

**齊行機構**
- 兩支長 lever 後段位於 cam shaft 下方，前端分叉在 vise 下方；凸輪壓下、彈簧頂起。justification lever 的彈簧強得多。LMP ch11 p.127–130
- 彈簧 BB-1：直徑 2 7/8"、長 14"、線徑 11/32"、19 圈。Cat.52 Table 24，p.162（PDF 180）
- 左、右兩支 justification rod 頂 justification bar，bar 推 spaceband 底端；右端 stud block 固定、左端浮動，斜向 brace rod 決定傾角。LMP ch11 p.125 Fig.2-11
- Cat.52 命名：first rod E-71、second rod E-2028、bar E-3615／E-3619、brace E-3614。p.19、21（PDF 31、33）

**兩次齊行的差別：資料互相矛盾**
- LMP ch22 p.288：第一次 bar **傾斜**上升（步驟 6），第二次 **水平**上升（步驟 13）。
- LMP ch11 p.128–130（Fig.8-11、10-11）：兩次都是**水平**上升，因為 vise closing lever 同時頂左 rod。
- 可能是舊式與新式的差別，LMP 沒講明。Cat.52 對 Model 31 仍列 brace 與 first／second rod，但無法據此判定。**動畫採哪一種要由主 session 決定。**

兩次之間鍋先前進做 face alignment 再退開（LMP ch22 步驟 10–11）。

**夾口與鑄模的間隙（數值不一，並列）**
- LMP ch11 p.126：約 .010"
- LMP ch12 p.149：不小於 .003"、不大於 .005"（調整值）
- Harding p.125（PDF 147，影像）：引原廠 .003"–.005"；舊機 .005"–.010"

**Vise automatic（安全停機）**（LMP ch10 p.113–116 Fig.4-10；Cat.52 p.22–23，PDF 34–35）
1. slide 完全降下時，頂端螺絲壓低 stop rod 約 **1/32"**，rod 上的 pawl 避開 mold disk dog。
2. disk 前進時 dog 越過 pawl，間隙約 .010"（小於 1/64"），機器繼續。
3. slide 沒到位時，dog 頂到 pawl，推 rod 向前 → stop lever → connecting bar → 離合器脫開。
4. 推出時由 bell crank 與 roller（滾在 slide 背面）壓下 rod，避免誤停。

**Pump stop**：行沒撐滿，右 jaw 不動，stop lever 留在 pump lever 的 catch block 下，柱塞不下降。
- 間隙：LMP ch13 p.156–158 為 **1/32"**；Erection 31（Model 31，僅 OCR）裝配時 stop lever 與 catch block 為 **1/64"**，兩者量測位置可能不同。

查不到：justification bar 兩次行程、兩支 lever 長度。找過 LMP ch11、ch22，Cat.52 p.18–21，Harding ch.XIII。

## C. 鑄模、模盤、模滑座（凸輪 3、9）

### C1. 鑄模
- 鉛條高（type high）**.918"**（23.32 mm）；鑄模前後厚 **.875"**（22.23 mm）。`[原文]` "Height to Paper, .918; Height of Mold, .875" Cat.52 p.43（PDF 55）。含 Model 31
- `[推算]` 兩者相差 .043"，即字面在鑄模前方的凸出量。
- universal adjustable：body **5–14 pt**、行長 4–30 em。30 em＝`[推算]` 約 4.98"（126.5 mm）。LMP ch12 p.139；Cat.52 p.43
- 組成：body、cap、左右 liner、keeper、posts。四支螺絲固定於盤（F-65，1/4"-24 x .715"），三支 cap screw 從盤緣壓 cap。liner 每 1/2 em 一種。LMP ch12 p.139–141 Fig.9-12
- cap 橫槽形成鉛條 ribs，前側深約 .015"，向後漸淺；liner taper .003"。LMP ch12 p.139–141、151
- recessed mold（10–14 pt）減重約 1/3。LMP ch12

### C2. 模盤
- **四模或六模**：LMP p.134 說一般四模、特殊機六模。Line 1949 p.[4]（PDF 4，影像）的 Model 31 頁把 Six-Mold Disk 列為**加價選配**。型錄對 30 em 機另列只裝兩個模的盤：F-1270、F-1273、F-1491（Cat.52 p.27，未限機型）。→ **Model 31 出廠裝幾個模：查不到**；確定的只有六模是選配。`[推算]` 建模用四模盤最合理（LMP 稱一般為四模）。
- 30 em 四模盤料號依模具組合而異：F-1355（4 UA）、F-1271（2 UA＋2 HL）、F-1572、F-1646、F-1871。Cat.52 p.26–27（PDF 38–39）。六模盤 F-6829，p.32–33（PDF 44–45）
- 形狀：前面平，後緣凸緣切齒，中央大軸承套在空心 stud 上（stud 通冷卻水）。LMP ch12 p.133–134 Fig.1-12
- **直徑、厚度、齒數：查不到。** 找過 LMP ch12、22，GM III，Cat.52 p.24–35，Harding ch.XIII–XV。
  - `[看圖]` 齒數由 LMP Fig.1-12 齒距概算約 **124**（各弧段算得 122–126）；用 Cat.52 照片算則散在 121–137。**把握低**，pinion 齒數也數不清，無法交叉驗證。
  - 約束：pinion 直徑正好是盤的 1/4，所以盤齒數須為 4 的倍數。LMP ch12 p.135
  - `[看圖]` 直徑：Fig.1-12 中盤外徑約為鑄模長的 1.9 倍；鑄模長必大於 4.98"，所以外徑至少約 9.5"。**把握低**，透視圖。
- 齒面：Fig.1-12 的盤齒與 pinion 齒看起來略斜。`[看圖]` 可能只是透視，把握低。

### C3. 定位
- 四個 locking stud 在盤前面，每次由水平直徑上的兩個進入 vise frame 上的 stud block（左、右各一）。LMP ch12 p.133
- 新 stud 量得 **.350"**（8.89 mm），未說是直徑或其他部位。dowel 3/16"。Harding p.136–137（PDF 158–159，影像）
- 新機的左 block 稍可活動，右 block 固定。Harding p.136；Cat.52 p.31（PDF 43）左 block 另有 holder，相符
- banking block 上下各一，只在**推出時**承擋；一個舊品高點量得 .940"。Harding p.137（PDF 159，影像）

### C4. 轉動（1/4 圈＋3/4 圈）
傳動鏈：mold turning cam 上的斜齒 segment → 小斜齒輪＋方塊（jack shaft）→ 大正齒輪 → 長軸後端小正齒輪 → 長軸前端 disk pinion → 盤。LMP ch12 p.134–137 Fig.4-12、5-12；Cat.52 p.24（PDF 36）有各件照片。

- 短 segment：推出位 → 鑄字位，**1/4 圈**。長 segment 為短的 **3 倍**：鑄字位 → 推出位，**3/4 圈**。LMP ch12 p.134
- pinion:盤＝1:4，pinion 一圈＝盤 1/4 圈。LMP ch12 p.135
- 停轉時，方塊的平面貼著 cam 上的淬硬 shoe 滑動，間隙約 .002"，因此不能轉。LMP 稱為 Geneva lock。p.135–137
- 長軸上有皮革襯 friction brake 消除慣性。LMP ch12 p.137 Fig.6-12
- bevel pinion 的兩種側邊分別為四齒與三齒。Harding p.140（僅 OCR）
- 換模：拉出 pinion 手把，空轉盤後再落入銷孔。六模盤的 pinion 有三孔、相距 120°，換一模轉 240°。LMP ch12 p.145–147
- segment、bevel pinion、正齒輪齒數：**查不到**。

### C5. 模滑座（mold slide）
- slide 斜邊在 column 左側滑道內，前端臂向左伸出，承載盤、back knife 與 guides；左端由 support screw 支撐。LMP ch12 p.137
- 由凸輪 9 側面的溝槽帶動 mold cam lever。roller：BB-70 為 1.502" x .495" x .623"；BB-136 為 1.504" x .745" x .625"。Cat.52 p.47（PDF 59）
- 每循環**前進兩次**：鑄字、推出。LMP ch12 p.137；ch22 步驟 4、20
- 齊行之間 disk 也會微退再前進。Harding p.124（PDF 146，影像）
- slide 行程：**查不到**。唯一相近數字是放倒 vise 第一位置時可手拉約 2"（LMP ch11 p.123），**不是**工作行程。`[推算]` 工作行程須大於 stud 進入 block 的深度。

## D. 熔鉛鍋與泵（凸輪 7、8）

**坩堝**
- 容量：LMP ch13 p.152、164 為約 **44 lb**（20 kg，電鍋相同）；Harding p.145 為約 38 lb（僅 OCR）。兩者並列，建議採 LMP（原廠）
- 液面正常在坩堝頂緣下約 1/2"。LMP ch13
- 外形：後方深井與鍋身，前方喉管上升到 mouthpiece。`[看圖]` LMP ch13 p.154 Fig.2-13 剖面（把握高，最適合建模）；Cat.52 p.80（PDF 98）是 30 em Micro-Therm 整鍋外觀，含控制盒、電纜與鍋腿
- 井側兩孔進料。Model 31 整鍋料號 F-7322（5, 29, 30, 31, 32）。Cat.52 p.83（PDF 101）

**Mouthpiece**
- 30 em 用 **13 支**螺絲（1/4"-24 x 3/8"）；**30 孔**成一列。LMP ch13 p.158–159；Cat.52 p.83
- 孔為錐形，後約 .062"、前約 .070"，用 No.52 鑽頭；孔間有 vent。LMP ch13 p.206
- 高度：孔剛在 mold body 上緣之上。LMP p.175 說在 6-pt 條中央；Micro-Therm 說 5-point（僅 OCR）

**柱塞**
- 井內徑 **2.000"**（50.80 mm），新柱塞 **1.998"**（50.75 mm）。Harding p.160（PDF 182，影像）；Loomis 對新品的實測，非原廠圖面
- 加大柱塞 .005／.010／.015"。GM III p.19（僅 OCR）
- 平時柱塞底剛好在井側孔上方，下降即封孔。Harding p.150–151（PDF 172–173，影像）
- 行程：**英吋值查不到**。只知行程終點 pump lever 的 lug 距 pot jacket 頂約 1/4"。Harding p.151
- pump cam 陡降，由 pump spring 拉下，填模時間小於 2 秒；柱塞側臂比 roller 臂長。LMP ch13 p.155–158
- 彈簧 B-319（30 em）：Table 26 為直徑 1 15/16"、B 8 15/16"、29 1/2 圈；Table 24 卻印 2 15/16"、B 6.638。**型錄自身不一致。** Cat.52 p.162–163（PDF 180–181）

**鍋腿與鍋擺動**
- 兩條彎腿樞在 **vise frame 軸**上，腿下端軸承可用螺絲上下、前後調整。LMP ch13 p.152
- pot lever 吊在鍋後上方的軸，下端經 eyebolt 與彈簧推鍋；凸輪 8 推 roller。LMP ch13 p.154 Fig.2-13；Cat.52 p.80 左下細部、p.98–99（PDF 116–117）
- 鍋前進兩次：face alignment、lockup。後退靠重力，卡住時由凸輪 9 上的 pot return cam 拉回。LMP ch13 p.155
- lockup 彈簧：7 1/2 圈、1/4" 線、直徑 1 5/16"、長 2 3/8"。鎖緊時圈間 3/64"–1/16"。冷鍋嘴壓力 550–650 lb、熱時約 900 lb。Harding p.147–148（PDF 169–170，影像；引 Pottle）
- LMP 的 lockup 間隙：pot lever spring 處 **3/16"**。ch12 p.138、ch13 p.154
- 擺動行程（英吋或角度）：**查不到**。找過 LMP ch13 全章、Harding 鍋章、Cat.52 p.80–109

**溫度（°F，並列）**

| 來源 | 坩堝 | 鍋嘴 |
|---|---|---|
| LMP ch13 | 535–550，Micro-Therm 設 535，上限 600 | 上限 525 |
| Micro-Therm（Comet，僅 OCR） | 535 | 約 500 |
| Harding p.147（影像） | 510–530 | 490；另引 475±3 |

Comet 30 em 鍋標稱 2800 W（僅 OCR），不宜套到 Model 31。

## E. 推出（凸輪 9 前進、凸輪 10 退回）

- universal ejector blade：厚 **.054"**，4-pt 用 .040"。最下一片 4 em 寬，其餘各 2 em。`[推算]` 30 em＝4＋13×2，共 14 片。LMP ch14 p.213 Fig.1-14。型錄另有 1、3、6、8、10、11 em 等，Cat.52 p.53（PDF 65）
- controller 依行長選取要推動的片數，由機器前方的 lever 與刻度設定。LMP ch14 p.213；Cat.52 p.55（PDF 67）
- 凸輪 9 大齒輪緣上的 ejector cam 推 pawl → ejector lever → link → slide 前進；凸輪 10 的 lug 推 shoe 退回。lever 與第一升降臂 lever **同軸**。LMP ch14 p.214 Fig.2-14
- Model 31 的 ejector lever 總成為 BB-420（5, 31, 32, 33, 34）。Cat.52 p.51（PDF 63）
- 前進終點：blade 剛過 knife block 下 liner 前端。LMP ch14 p.216–217。Harding（僅 OCR）：inside galley 過 galley 後板 1/32"、outside galley 過 chute 直緣 1/32"
- blade 與鑄模平面間隙約 .002"。Harding p.136（PDF 158，影像）
- 總行程英吋：**查不到**。`[推算]` 至少要大於鑄模厚 .875"，加上 knife block 深度。

## F. 修刀與鉛條盤

**Back knife**：在 slide 前臂左端、盤的後方。盤轉 3/4 圈時輕貼鑄模背面，把鉛條底修平到 .918"。兩支方頭調整螺絲、兩支夾緊螺絲。LMP ch12 p.144 Fig.16-12。Cat.52：F-1190（30 em）

**左右 side knife**：在 vise frame 的 knife block 上，推出一開始就修邊，此時鉛條大部分仍在模內。LMP ch15 p.219
- 左刀固定，修平滑面的突出；右刀可動，削 ribs 定厚度。
- universal knife block：**20 個** setting screw，5–45 pt，前方旋鈕選擇。LMP ch15 p.219–221 Fig.1-15、2-15；Cat.52 p.65（PDF 83）
- 出口兩片鋼板引導鉛條；spring plate 位移 .005"。LMP ch15 p.223–225

**鉛條盤與 slug lever**（LMP ch16 p.228–231 Fig.4-16；Cat.52 p.77、79，PDF 95、97）
- 鉛條由 chute 落入傾斜 galley，皮革 slug adjuster 使它轉略多於 1/4 圈、面朝上。
- slug lever：第一升降臂 slide 上的 cam 在鑄後**上升**時推動 sliding piece → operating arm → shaft → link → slug lever，把鉛條往左推；自重回位，過載由扭簧吸收。
- 垂直 galley（p.226）是舊式。Model 31 的正面照片可見斜置長盤（Line 1949 p.[4]，`[看圖]` 把握中等）。

## G. 動作順序與主凸輪

凸輪從機器後方由右數起（LMP ch22 p.286–289 Fig.1-22）：1 first elevator、2 distributor shifter、3 mold turning、4 vise closing、5 justification、6 second elevator、7 pump、8 pot、9 mold cam＋主齒輪（132 齒）、10 delivery & transfer。
Cat.52 p.136（PDF 154）的 30 em 凸輪組：3＋4（vise closing and mold turning）、5＋6、7＋8 各為同一個零件。Model 31 整組 C-2000／C-1587（5, 31, 32），p.137。

| 步驟（LMP ch22） | 動作 | 凸輪 |
|---|---|---|
| 1 | 第一升降臂下降約 5" | 1 |
| 2 | 左 jaw 閉合到行長 | 4 |
| 3 | 盤轉 1/4 圈到鑄字位 | 3 |
| 4 | mold slide 前進，stud 入 block | 9 |
| 5–6 | vise closing 升；第一次齊行 | 4、5 |
| 7–8 | justification、vise closing 降 | 5、4 |
| 9 | 升降臂對位上升 .010" | 1 |
| 10–11 | 鍋前進 face alignment，再退 | 8 |
| 12–13 | vise closing 升；第二次齊行 | 4、5 |
| 14 | 鍋 lockup | 8 |
| 15 | 柱塞降、鑄字、柱塞升 | 7 |
| 16–17 | 釋壓；鍋與 slide 後退，鍋續退 | 1、4、5、8、9 |
| 18 | 盤轉 3/4 圈、back knife 修底；升降臂上升約 13"，帶動 slug lever | 3、1 |
| 19 | transfer | 1、6、10 |
| 20 | slide 第二次前進；ejector 推出，side knife 修邊 | 9 |
| 21 | 升降臂回 normal | 1 |
| 22 | slide 退（9）、ejector 退（10） | 9、10 |

步驟 16、19 的凸輪對應是依各章機構 `[推算]`，不是 ch22 的逐條標示。

## H. Cat.52 圖版索引（左頁圖、右頁料號）

| 機構 | 圖版印刷頁（PDF） |
|---|---|
| First elevator jaw | 1–2（11–12） |
| First elevator lever and slide | 4（14） |
| Vise | 8–10（18–20） |
| Vise jaw L.H. adjustment | 13–14（23–24） |
| Vise jaw | 16（28） |
| Vise closing／justification levers | 18、20（30、32） |
| Vise automatic stop | 22（34） |
| Mold driving | 24（36） |
| Mold disk；six pocket | 26、28、30；32、34（38、40、42；44、46） |
| Molds | 42–45（54–57） |
| Mold cam lever | 46（58） |
| Ejector lever；slide；controller | 50、52、54（62、64、66） |
| Knife block | 60–62、64（78–80、82） |
| Galley；slug lever | 76、78（94、96） |
| Pot Micro-Therm 30 em | 80、82（98、100） |
| Pot lever | 98（116） |
| Pump；plunger；stop | 100、102；104；106、108（118、120；122；124、126） |
| Cams 30 em | 136、140、142（154、158、160） |

實際看過影像的圖版：PDF 34、36、38、44、98、154。其餘圖版只確認頁眉（PDF 66 起）或由右頁推得（PDF 65 以前），沒有逐一細看。

## I. 查不到的尺寸（建模需自行估）

齊行 bar 行程；mold slide 工作行程；鍋擺動量；柱塞行程；盤直徑、厚度、齒數；segment 與 bevel pinion 齒數；ejector 總行程；各 lever 臂長；vise frame 外形尺寸。
建議以 LMP ch13 Fig.2-13 剖面取比例，用柱塞 1.998" 與鑄模 .875" 當比例尺；ch12 Fig.1-12 是透視圖，只適合看配置。圖中比例是否忠實未經驗證。
