import Foundation

struct CIFVector: Equatable {
    var x: Double
    var y: Double
    var z: Double

    static func + (a: CIFVector, b: CIFVector) -> CIFVector { CIFVector(x: a.x + b.x, y: a.y + b.y, z: a.z + b.z) }
    static func - (a: CIFVector, b: CIFVector) -> CIFVector { CIFVector(x: a.x - b.x, y: a.y - b.y, z: a.z - b.z) }
    static func dot(_ a: CIFVector, _ b: CIFVector) -> Double { a.x * b.x + a.y * b.y + a.z * b.z }
    var length: Double { Self.dot(self, self).squareRoot() }

    func map(_ transform: (Double) -> Double) -> CIFVector {
        CIFVector(x: transform(x), y: transform(y), z: transform(z))
    }
}

/// Unit-cell metrics with the a axis along x and the b axis in the xy plane.
struct CIFUnitCell {
    private let ax: Double
    private let bx: Double
    private let by: Double
    private let cx: Double
    private let cy: Double
    private let cz: Double

    init?(block: CIFDocument.Block) {
        func value(_ name: String) -> Double? { CIFDocument.number(block.items["_cell_\(name)"]) }
        guard let a = value("length_a"), let b = value("length_b"), let c = value("length_c"),
            a > 0, b > 0, c > 0
        else { return nil }
        func cosine(_ name: String) -> Double {
            let angle = value(name) ?? 90
            return angle == 90 ? 0 : cos(angle * .pi / 180)
        }
        let cosAlpha = cosine("angle_alpha")
        let cosBeta = cosine("angle_beta")
        let cosGamma = cosine("angle_gamma")
        let sinGamma = (1 - cosGamma * cosGamma).squareRoot()
        guard sinGamma > 1e-6 else { return nil }
        ax = a
        bx = b * cosGamma
        by = b * sinGamma
        cx = c * cosBeta
        cy = c * (cosAlpha - cosBeta * cosGamma) / sinGamma
        let squared = c * c - cx * cx - cy * cy
        guard squared > 1e-6 else { return nil }
        cz = squared.squareRoot()
    }

    func cartesian(_ f: CIFVector) -> CIFVector {
        CIFVector(x: ax * f.x + bx * f.y + cx * f.z, y: by * f.y + cy * f.z, z: cz * f.z)
    }

    func fractional(_ p: CIFVector) -> CIFVector {
        let z = p.z / cz
        let y = (p.y - cy * z) / by
        return CIFVector(x: (p.x - bx * y - cx * z) / ax, y: y, z: z)
    }
}

/// One symmetry operation in `x,y,z` notation.
struct CIFSymmetryOperation {
    private var rows: [(x: Double, y: Double, z: Double, shift: Double)] = []

    init?(_ text: String) {
        let parts = text.lowercased().filter { !$0.isWhitespace && $0 != "'" && $0 != "\"" }
            .split(separator: ",", omittingEmptySubsequences: false)
        guard parts.count == 3 else { return nil }
        for part in parts {
            guard let row = Self.row(part) else { return nil }
            rows.append(row)
        }
    }

    func apply(_ p: CIFVector) -> CIFVector {
        func value(_ row: (x: Double, y: Double, z: Double, shift: Double)) -> Double {
            row.x * p.x + row.y * p.y + row.z * p.z + row.shift
        }
        return CIFVector(x: value(rows[0]), y: value(rows[1]), z: value(rows[2]))
    }

    private static func row(_ text: Substring) -> (x: Double, y: Double, z: Double, shift: Double)? {
        var result = (x: 0.0, y: 0.0, z: 0.0, shift: 0.0)
        var term = ""
        func flush() -> Bool {
            guard !term.isEmpty else { return true }
            defer { term = "" }
            var body = Substring(term)
            var sign = 1.0
            while let first = body.first, first == "+" || first == "-" {
                if first == "-" { sign = -sign }
                body = body.dropFirst()
            }
            let axis = body.last.flatMap { "xyz".contains($0) ? $0 : nil }
            if axis != nil { body = body.dropLast() }
            if body.last == "*" { body = body.dropLast() }
            var value = 1.0
            if !body.isEmpty {
                let fraction = body.split(separator: "/")
                guard let numerator = fraction.first.flatMap({ Double($0) }) else { return false }
                value = numerator
                if fraction.count == 2 {
                    guard let denominator = Double(fraction[1]), denominator != 0 else { return false }
                    value /= denominator
                } else if fraction.count > 2 {
                    return false
                }
            } else if axis == nil {
                return false
            }
            guard value.isFinite, abs(value) <= 1_000 else { return false }
            switch axis {
            case "x": result.x += sign * value
            case "y": result.y += sign * value
            case "z": result.z += sign * value
            default: result.shift += sign * value
            }
            return true
        }
        for character in text {
            if character == "+" || character == "-" {
                guard flush() else { return nil }
            }
            term.append(character)
        }
        return flush() ? result : nil
    }
}
