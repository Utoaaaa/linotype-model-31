// 取出 PDF 文字層（macOS PDFKit，不需安裝套件）
// 用法：osascript -l JavaScript tools/pdftext.js <pdf 絕對路徑> [起頁] [迄頁]
// 輸出到標準輸出，每頁前加一行「=== p<頁次> ===」。沒有文字層的頁會是空白。
ObjC.import('Foundation');
ObjC.import('Quartz');

function run(argv) {
  const doc = $.PDFDocument.alloc.initWithURL($.NSURL.fileURLWithPath(argv[0]));
  if (doc.isNil()) return 'cannot open ' + argv[0];
  const n = doc.pageCount;
  const a = argv[1] ? parseInt(argv[1]) : 1;
  const b = argv[2] ? Math.min(parseInt(argv[2]), n) : n;
  const out = [];
  for (let i = a; i <= b; i++) {
    const s = doc.pageAtIndex(i - 1).string;
    out.push('=== p' + i + ' ===\n' + (s.isNil() ? '' : ObjC.unwrap(s)));
  }
  return out.join('\n');
}
