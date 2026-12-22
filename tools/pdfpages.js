#!/usr/bin/osascript -l JavaScript
// 用 macOS 內建 PDFKit 把 PDF 頁面轉成 JPEG（不需要 poppler）。
// 用法：osascript -l JavaScript tools/pdfpages.js <pdf> <outdir> <first> <last> [longEdgePx=1600]
// 頁碼從 1 起算（PDF 頁次，不是印刷頁碼）。印出頁數與每個輸出檔。
ObjC.import('Quartz');
ObjC.import('AppKit');

function run(argv) {
  const [pdfPath, outDir, firstArg, lastArg, edgeArg] = argv;
  const fm = $.NSFileManager.defaultManager;
  fm.createDirectoryAtPathWithIntermediateDirectoriesAttributesError(outDir, true, $(), null);
  const doc = $.PDFDocument.alloc.initWithURL($.NSURL.fileURLWithPath(pdfPath));
  if (doc.isNil()) { return 'ERROR cannot open ' + pdfPath; }
  const n = doc.pageCount;
  const lines = ['PAGES ' + n];
  if (!firstArg) { return lines.join('\n'); }
  const first = Math.max(1, parseInt(firstArg));
  const last = Math.min(n, parseInt(lastArg || firstArg));
  const edge = parseInt(edgeArg || '1600');
  const base = ObjC.unwrap($(pdfPath).lastPathComponent.stringByDeletingPathExtension);
  for (let i = first; i <= last; i++) {
    const page = doc.pageAtIndex(i - 1);
    const b = page.boundsForBox($.kPDFDisplayBoxMediaBox);
    const s = edge / Math.max(b.size.width, b.size.height);
    const img = page.thumbnailOfSizeForBox($.NSMakeSize(b.size.width * s, b.size.height * s), $.kPDFDisplayBoxMediaBox);
    const rep = $.NSBitmapImageRep.imageRepWithData(img.TIFFRepresentation);
    const props = $.NSDictionary.dictionaryWithObjectForKey($.NSNumber.numberWithDouble(0.85), $.NSImageCompressionFactor);
    const data = rep.representationUsingTypeProperties($.NSBitmapImageFileTypeJPEG, props);
    const out = outDir + '/' + base.slice(0, 40) + '_p' + ('000' + i).slice(-3) + '.jpg';
    data.writeToFileAtomically(out, true);
    lines.push(out + ' ' + rep.pixelsWide + 'x' + rep.pixelsHigh);
  }
  return lines.join('\n');
}
