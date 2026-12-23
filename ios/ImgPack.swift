import Foundation

/// Lossless repacker for JPEG and PNG files, for iOS and macOS.
/// Setup: add imgpack.c and imgpack.h to the app target, and put `#include "imgpack.h"` in the bridging header.
/// Call off the main thread: a 12-megapixel photo can take a few seconds.
public enum ImgPack {
    public enum Level: Int32 {
        /// Quick.
        case fast = 1
        /// Smallest files, several times the CPU work.
        case max = 2
    }

    /// Packs the bytes of a JPEG or PNG file. Unpacking the result gives back exactly the same bytes.
    /// Any other data is accepted too and stored unchanged.
    /// - Parameters:
    ///   - level: `.fast` or `.max`
    ///   - threads: 0 = one per CPU core
    ///   - verify: unpack and compare before returning (about doubles the time)
    /// - Returns: the packed bytes, or nil if memory ran out
    public static func compress(_ file: Data, level: Level = .fast, threads: Int32 = 0, verify: Bool = false) -> Data? {
        run(file) { imgpack_compress($0, $1, $2, $3, level.rawValue, threads, verify ? 1 : 0) }
    }

    /// Restores the original bytes. Returns nil if the data is damaged or memory ran out.
    public static func decompress(_ packed: Data, threads: Int32 = 0) -> Data? {
        run(packed) { imgpack_decompress($0, $1, $2, $3, threads) }
    }

    private static func run(_ input: Data,
                            _ call: (UnsafePointer<UInt8>?, Int, UnsafeMutablePointer<UnsafeMutablePointer<UInt8>?>, UnsafeMutablePointer<Int>) -> Int32) -> Data? {
        var out: UnsafeMutablePointer<UInt8>? = nil
        var count = 0
        let rc = input.withUnsafeBytes { call($0.bindMemory(to: UInt8.self).baseAddress, input.count, &out, &count) }
        defer { imgpack_free(out) }
        guard rc == IMGPACK_OK else { return nil }
        guard let bytes = out, count > 0 else { return Data() }
        return Data(bytes: bytes, count: count)
    }
}
