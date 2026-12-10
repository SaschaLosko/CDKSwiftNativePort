import Foundation

/// A parsed CIF 1.1 file: data blocks of single items and loops.
///
/// Item names are lowercased and use `_` in place of the mmCIF category separator `.`, so the core
/// and macromolecular dictionaries share one spelling (`_atom_site.Cartn_x` reads as
/// `_atom_site_cartn_x`).
struct CIFDocument {
    struct Loop {
        let tags: [String]
        let values: [String]
        var rowCount: Int { tags.isEmpty ? 0 : values.count / tags.count }

        func column(_ tag: String) -> Int? { tags.firstIndex(of: tag) }

        func value(_ row: Int, _ column: Int?) -> String? {
            guard let column else { return nil }
            return CIFDocument.known(values[row * tags.count + column])
        }
    }

    struct Block {
        let name: String
        var items: [String: String] = [:]
        var loops: [Loop] = []

        func item(_ tags: String...) -> String? {
            tags.lazy.compactMap { items[$0].flatMap(CIFDocument.known) }.first
        }

        /// The table that holds `tag`. A category with a single row may be written without a loop.
        func table(category: String, requiring tag: String) -> Loop? {
            if let loop = loops.first(where: { $0.tags.contains(tag) }) { return loop }
            guard items[tag] != nil else { return nil }
            let tags = items.keys.filter { $0.hasPrefix(category) }.sorted()
            return Loop(tags: tags, values: tags.map { items[$0] ?? "?" })
        }
    }

    let blocks: [Block]

    /// `nil` for the CIF placeholders `?` (unknown) and `.` (not applicable).
    static func known(_ value: String) -> String? {
        value.isEmpty || value == "?" || value == "." ? nil : value
    }

    init(text: String) {
        var tokenizer = Tokenizer(bytes: Array(text.utf8))
        var blocks: [Block] = []
        var pendingTag: String?
        var loopTags: [String]?
        var loopValues: [String] = []

        func closeLoop() {
            guard let tags = loopTags else { return }
            loopTags = nil
            defer { loopValues = [] }
            guard !tags.isEmpty, !loopValues.isEmpty, !blocks.isEmpty else { return }
            // A truncated last row is dropped rather than read against the wrong columns.
            let complete = loopValues.count - loopValues.count % tags.count
            blocks[blocks.count - 1].loops.append(Loop(tags: tags, values: Array(loopValues.prefix(complete))))
        }

        while let token = tokenizer.next() {
            switch token {
            case .block(let name):
                closeLoop()
                pendingTag = nil
                blocks.append(Block(name: name))
            case .loop:
                closeLoop()
                pendingTag = nil
                loopTags = []
            case .tag(let raw):
                let tag = raw.lowercased().replacingOccurrences(of: ".", with: "_")
                if loopTags != nil, loopValues.isEmpty {
                    loopTags?.append(tag)
                } else {
                    closeLoop()
                    pendingTag = tag
                }
            case .value(let value):
                if loopTags?.isEmpty == false {
                    loopValues.append(value)
                } else if let tag = pendingTag {
                    pendingTag = nil
                    if !blocks.isEmpty { blocks[blocks.count - 1].items[tag] = value }
                }
            case .ignored:
                closeLoop()
                pendingTag = nil
            }
        }
        closeLoop()
        self.blocks = blocks
    }

    private enum Token {
        case block(String)
        case loop
        case tag(String)
        case value(String)
        case ignored
    }

    private struct Tokenizer {
        let bytes: [UInt8]
        var index = 0

        private static let newline = UInt8(ascii: "\n")
        private static let carriageReturn = UInt8(ascii: "\r")
        private static let semicolon = UInt8(ascii: ";")

        init(bytes: [UInt8]) {
            self.bytes = bytes
            if bytes.starts(with: [0xEF, 0xBB, 0xBF]) { index = 3 }
        }

        mutating func next() -> Token? {
            skipBlanksAndComments()
            guard index < bytes.count else { return nil }
            let first = bytes[index]
            if first == Self.semicolon, isLineStart(index) { return .value(textField()) }
            if first == UInt8(ascii: "'") || first == UInt8(ascii: "\"") { return .value(quoted(by: first)) }

            let start = index
            while index < bytes.count, !Self.isBlank(bytes[index]) { index += 1 }
            let word = string(start, index)
            if first == UInt8(ascii: "_") { return .tag(word) }
            if first == UInt8(ascii: "d") || first == UInt8(ascii: "D"), word.lowercased().hasPrefix("data_") {
                return .block(String(word.dropFirst(5)))
            }
            if word.count <= 64, let keyword = Self.keyword(word.lowercased()) { return keyword }
            return .value(word)
        }

        private static func keyword(_ word: String) -> Token? {
            if word == "loop_" { return .loop }
            if word == "global_" || word == "stop_" || word.hasPrefix("save_") { return .ignored }
            return nil
        }

        private static func isBlank(_ byte: UInt8) -> Bool {
            byte == 0x20 || byte == 0x09 || byte == newline || byte == carriageReturn
        }

        private func isLineStart(_ position: Int) -> Bool {
            position == 0 || bytes[position - 1] == Self.newline || bytes[position - 1] == Self.carriageReturn
        }

        private func string(_ start: Int, _ end: Int) -> String {
            String(decoding: bytes[start..<end], as: UTF8.self)
        }

        private mutating func skipBlanksAndComments() {
            while index < bytes.count {
                if Self.isBlank(bytes[index]) {
                    index += 1
                } else if bytes[index] == UInt8(ascii: "#") {
                    while index < bytes.count, bytes[index] != Self.newline, bytes[index] != Self.carriageReturn {
                        index += 1
                    }
                } else {
                    return
                }
            }
        }

        /// A quote closes only before a blank, so `'5'-end'` is one value.
        private mutating func quoted(by quote: UInt8) -> String {
            if index + 2 < bytes.count, bytes[index + 1] == quote, bytes[index + 2] == quote {
                return tripleQuoted(by: quote)
            }
            index += 1
            let start = index
            while index < bytes.count, bytes[index] != Self.newline, bytes[index] != Self.carriageReturn {
                if bytes[index] == quote, index + 1 == bytes.count || Self.isBlank(bytes[index + 1]) {
                    index += 1
                    return string(start, index - 1)
                }
                index += 1
            }
            return string(start, index)
        }

        private mutating func tripleQuoted(by quote: UInt8) -> String {
            index += 3
            let start = index
            while index < bytes.count {
                if index + 2 < bytes.count, bytes[index] == quote, bytes[index + 1] == quote,
                    bytes[index + 2] == quote
                {
                    index += 3
                    return string(start, index - 3)
                }
                index += 1
            }
            return string(start, index)
        }

        private mutating func textField() -> String {
            index += 1
            let start = index
            while index < bytes.count {
                if bytes[index] == Self.semicolon, isLineStart(index) {
                    index += 1
                    return string(start, index - 1).trimmingCharacters(in: .whitespacesAndNewlines)
                }
                index += 1
            }
            return string(start, index).trimmingCharacters(in: .whitespacesAndNewlines)
        }
    }
}

extension CIFDocument {
    /// Reads a CIF number, ignoring the standard uncertainty in `1.234(5)`.
    ///
    /// Values that are not finite, or too large to be a coordinate or a cell length, are rejected
    /// here so that no later step has to guard its arithmetic against them.
    static func number(_ raw: String?) -> Double? {
        guard let raw, let value = known(raw) else { return nil }
        let digits = value.firstIndex(of: "(").map { value[..<$0] } ?? Substring(value)
        guard let number = Double(digits), number.isFinite, abs(number) <= 1e6 else { return nil }
        return number
    }
}
