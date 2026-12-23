package imgpack;

/**
 * Lossless repacker for JPEG and PNG files. Works from Java and Kotlin.
 * Call from a background thread: a 12-megapixel photo can take a few seconds.
 * The package name must stay "imgpack", because the native library looks the class up by name.
 */
public final class ImgPack {
    static { System.loadLibrary("imgpack"); }
    private ImgPack() {}

    /** Quick. */
    public static final int FAST = 1;
    /** Smallest files, several times the CPU work. */
    public static final int MAX = 2;

    /**
     * Packs the bytes of a JPEG or PNG file. Unpacking the result gives back exactly the same bytes.
     * Any other data is accepted too and stored unchanged.
     * @param level   FAST or MAX
     * @param threads 0 = one per CPU core
     * @param verify  unpack and compare before returning (about doubles the time)
     * @return the packed bytes, or null if memory ran out
     */
    public static native byte[] compress(byte[] file, int level, int threads, boolean verify);

    /** Restores the original bytes. Returns null if the data is damaged or memory ran out. */
    public static native byte[] decompress(byte[] packed, int threads);
}
