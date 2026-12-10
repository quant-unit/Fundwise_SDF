// Text recognition for scanned PDFs with Apple's Vision framework (macOS, nothing to install).
//
//   swiftc -O ocr_pdf.swift -o /tmp/ocr_pdf
//   /tmp/ocr_pdf report.pdf --find "matrix|summit|kohlberg"   # pages with at least 4 matches
//   /tmp/ocr_pdf report.pdf 239 242                           # text of pages 239-242, cells split by " | "
//   /tmp/ocr_pdf report.pdf 239 242 --tsv                     # one cell per line: page, x0, y0, x1, y1, text
//
// The --tsv boxes are page fractions with y measured from the top; fund_library/ocr.py uses them
// to straighten tilted scans before it groups cells into rows.
// Digits can be wrong or missing: check every row against the printed totals and the page image.
import Foundation
import PDFKit
import Vision

let args = CommandLine.arguments
guard args.count == 4 || (args.count == 5 && args[4] == "--tsv"), let doc = PDFDocument(url: URL(fileURLWithPath: args[1])) else {
    print("usage: ocr_pdf file.pdf --find regex | ocr_pdf file.pdf first last [--tsv]"); exit(1)
}

func cells(_ n: Int, scale: CGFloat) -> [(box: CGRect, text: String)] {
    guard let page = doc.page(at: n - 1) else { return [] }
    let b = page.bounds(for: .mediaBox)
    let image = page.thumbnail(of: CGSize(width: b.width * scale, height: b.height * scale), for: .mediaBox)
    guard let cg = image.cgImage(forProposedRect: nil, context: nil, hints: nil) else { return [] }
    let request = VNRecognizeTextRequest()
    request.recognitionLevel = .accurate
    request.usesLanguageCorrection = false
    try? VNImageRequestHandler(cgImage: cg, options: [:]).perform([request])
    return (request.results ?? []).compactMap { r in r.topCandidates(1).first.map { (r.boundingBox, $0.string) } }
}

if args[2] == "--find" {
    let regex = try! NSRegularExpression(pattern: args[3], options: .caseInsensitive)
    for n in 1...doc.pageCount {
        autoreleasepool {
            let t = cells(n, scale: 1.8).map { $0.text }.joined(separator: " ")
            let hits = regex.numberOfMatches(in: t, range: NSRange(t.startIndex..., in: t))
            if hits >= 4 { print("p. \(n), \(hits) matches: \(t.prefix(150))") }
        }
    }
} else if args.count == 5, let first = Int(args[2]), let last = Int(args[3]), first >= 1, first <= last {
    for n in first...min(last, doc.pageCount) {
        autoreleasepool {
            for c in cells(n, scale: 3) {
                let t = c.text.replacingOccurrences(of: "\t", with: " ")
                print(String(format: "%d\t%.5f\t%.5f\t%.5f\t%.5f\t", n, c.box.minX, 1 - c.box.maxY, c.box.maxX, 1 - c.box.minY) + t)
            }
        }
    }
} else if let first = Int(args[2]), let last = Int(args[3]), first >= 1, first <= last {
    for n in first...last {
        print("=== p. \(n)")
        var rows: [[(box: CGRect, text: String)]] = []
        for c in cells(n, scale: 3).sorted(by: { $0.box.midY > $1.box.midY }) {   // top to bottom
            if let y = rows.last?.first?.box.midY, abs(y - c.box.midY) < 0.006 { rows[rows.count - 1].append(c) } else { rows.append([c]) }
        }
        for r in rows { print(r.sorted { $0.box.minX < $1.box.minX }.map { $0.text }.joined(separator: " | ")) }
    }
}
