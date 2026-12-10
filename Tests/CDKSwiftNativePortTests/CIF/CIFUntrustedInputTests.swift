import Foundation
import XCTest

@testable import CDKSwiftNativePort

/// A CIF reader runs on files from anywhere. It may reject a damaged file; it must not trap, hang
/// or exhaust a small thread stack.
final class CIFUntrustedInputTests: XCTestCase {
    private struct Generator: RandomNumberGenerator {
        var state: UInt64
        mutating func next() -> UInt64 {
            state &+= 0x9E37_79B9_7F4A_7C15
            var z = state
            z = (z ^ (z >> 30)) &* 0xBF58_476D_1CE4_E5B9
            z = (z ^ (z >> 27)) &* 0x94D0_49BB_1331_11EB
            return z ^ (z >> 31)
        }
    }

    private static let hostileTokens = [
        "nan", "inf", "-inf", "1e400", "-1e308", "1e308", "99999999999999999999", "-0", "0", ".", "?", "''", ";",
        "loop_", "data_", "_atom_site_fract_x", "1/0", "x,y", "1e5", "-1e5", "0.0000001", "(", "1(", "+", "-",
    ]

    private func mutate(_ text: String, using generator: inout Generator) -> String {
        var lines = text.components(separatedBy: "\n")
        for _ in 0..<Int.random(in: 1...4, using: &generator) {
            guard !lines.isEmpty else { break }
            let line = Int.random(in: 0..<lines.count, using: &generator)
            var fields = lines[line].split(separator: " ", omittingEmptySubsequences: false).map(String.init)
            switch Int.random(in: 0..<6, using: &generator) {
            case 0: lines.remove(at: line)
            case 1: lines.insert(lines[line], at: line)
            case 2: lines.swapAt(line, Int.random(in: 0..<lines.count, using: &generator))
            case 3 where !fields.isEmpty:
                fields.remove(at: Int.random(in: 0..<fields.count, using: &generator))
                lines[line] = fields.joined(separator: " ")
            case 4:
                var bytes = Array(lines[line].utf8)
                if !bytes.isEmpty {
                    bytes[Int.random(in: 0..<bytes.count, using: &generator)] = UInt8.random(
                        in: 9...126, using: &generator)
                }
                lines[line] = String(decoding: bytes, as: UTF8.self)
            default:
                let token = Self.hostileTokens[Int.random(in: 0..<Self.hostileTokens.count, using: &generator)]
                if fields.isEmpty {
                    lines[line] = token
                } else {
                    fields[Int.random(in: 0..<fields.count, using: &generator)] = token
                    lines[line] = fields.joined(separator: " ")
                }
            }
        }
        return lines.joined(separator: "\n")
    }

    /// Runs `work` on a thread with the 512 KB stack that system extension workers get.
    private func onSmallStack(_ work: @escaping @Sendable () -> Void) {
        let done = expectation(description: "small stack")
        let thread = Thread {
            work()
            done.fulfill()
        }
        thread.stackSize = 512 * 1024
        thread.start()
        wait(for: [done], timeout: 120)
    }

    func testMutatedFilesAreRejectedWithoutTrapping() throws {
        let component = try CDKCIFWriter.write(try CDKSMILESReader.read(text: "OC(=O)c1ccccc1[N+](=O)[O-]"))
        let seeds = [CIFReaderTests.urea, CIFReaderTests.macromolecular, component]
        let iterations = ProcessInfo.processInfo.environment["CIF_FUZZ_ITERATIONS"].flatMap(Int.init) ?? 400
        var inputs: [String] = []
        var generator = Generator(state: 0x4349_4620_7465_7374)
        for seed in seeds {
            for _ in 0..<iterations { inputs.append(mutate(seed, using: &generator)) }
        }
        let batch = inputs
        onSmallStack {
            for input in batch {
                _ = try? CDKCIFReader.read(text: input)
                _ = try? CDKFileImporter.readMolecules(text: input, fileExtension: "txt")
            }
        }
    }

    func testHostileShapesStayWithinTimeAndStack() {
        // A long conjugated chain without hydrogens: every atom wants a double bond.
        let chain = (0..<6_000).map { index in
            String(format: "C%d C %.3f %.3f 0", index, Double(index) * 1.21, index % 2 == 0 ? 0.0 : 0.70)
        }
        // Atoms piled on a few points, and coordinates far outside any crystal.
        let pile = (0..<3_000).map { "C\($0) C \(Double($0 % 7) * 0.9) 0 0" }
        let far = ["C1 C 999999 -999999 999999", "C2 C 1e30 0 0", "C3 C 0 0 0", "C4 C nan 0 0"]
        let header =
            "data_x\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_Cartn_x\n_atom_site_Cartn_y\n_atom_site_Cartn_z\n"
        // Every symmetry operation maps the atom somewhere new, in a cell smaller than a bond.
        let dense =
            "data_dense\n_cell_length_a 0.9\n_cell_length_b 0.9\n_cell_length_c 0.9\nloop_\n_symmetry_equiv_pos_as_xyz\n"
            + (0..<400).map { "x+\($0)/401,y+\($0)/397,z" }.joined(separator: "\n")
            + "\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n"
            + (0..<40).map { "C\($0) 0.\($0 + 10) 0.3 0.7" }.joined(separator: "\n")
        let deep = String(repeating: "loop_\n_a\n", count: 20_000) + String(repeating: "'", count: 50_000)
        let inputs = [
            header + chain.joined(separator: "\n"), header + pile.joined(separator: "\n"),
            header + far.joined(separator: "\n"), dense, deep, "data_", "data_\nloop_", ";\n", "data_a\n_x\n;",
        ]
        onSmallStack {
            for input in inputs { _ = try? CDKCIFReader.read(text: input) }
        }
    }
}
