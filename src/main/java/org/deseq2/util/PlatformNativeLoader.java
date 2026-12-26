package org.deseq2.util;

import java.io.File;

/**
 * Cross-platform native library loader for OpenBLAS/LAPACK.
 *
 * Automatically detects the platform and loads the appropriate native library
 * for BLAS/LAPACK operations.
 *
 * Supported platforms:
 * - Linux x86_64
 * - Linux aarch64 (ARM64)
 * - Windows x86_64
 * - macOS x86_64 (Intel)
 * - macOS aarch64 (Apple Silicon)
 */
public class PlatformNativeLoader {

    private static boolean loaded = false;
    private static String detectedPlatform = null;
    private static String libraryPath = null;

    /**
     * Platform identifiers
     */
    public enum Platform {
        LINUX_X86_64("linux-x86_64", "libopenblas.so"),
        LINUX_AARCH64("linux-aarch64", "libopenblas.so"),
        WINDOWS_X86_64("windows-x86_64", "libopenblas.dll"),
        OSX_X86_64("osx-x86_64", "libopenblas.dylib"),
        OSX_AARCH64("osx-aarch64", "libopenblas.dylib"),
        UNKNOWN("unknown", null);

        private final String platformId;
        private final String libraryName;

        Platform(String platformId, String libraryName) {
            this.platformId = platformId;
            this.libraryName = libraryName;
        }

        public String getPlatformId() {
            return platformId;
        }

        public String getLibraryName() {
            return libraryName;
        }
    }

    /**
     * Detect the current platform
     */
    public static Platform detectPlatform() {
        String osName = System.getProperty("os.name").toLowerCase();
        String osArch = System.getProperty("os.arch").toLowerCase();

        System.out.println("Detecting platform:");
        System.out.println("  OS Name: " + osName);
        System.out.println("  OS Arch: " + osArch);

        // Normalize architecture names
        String arch;
        if (osArch.contains("amd64") || osArch.contains("x86_64")) {
            arch = "x86_64";
        } else if (osArch.contains("aarch64") || osArch.contains("arm64")) {
            arch = "aarch64";
        } else {
            System.err.println("  Warning: Unsupported architecture: " + osArch);
            return Platform.UNKNOWN;
        }

        // Detect OS
        if (osName.contains("linux")) {
            if (arch.equals("x86_64")) {
                return Platform.LINUX_X86_64;
            } else if (arch.equals("aarch64")) {
                return Platform.LINUX_AARCH64;
            }
        } else if (osName.contains("windows")) {
            if (arch.equals("x86_64")) {
                return Platform.WINDOWS_X86_64;
            }
        } else if (osName.contains("mac") || osName.contains("darwin")) {
            if (arch.equals("x86_64")) {
                return Platform.OSX_X86_64;
            } else if (arch.equals("aarch64")) {
                return Platform.OSX_AARCH64;
            }
        }

        System.err.println("  Warning: Unsupported platform: " + osName + " / " + osArch);
        return Platform.UNKNOWN;
    }

    /**
     * Get the library directory for the detected platform
     */
    public static File getPlatformLibraryDir() {
        Platform platform = detectPlatform();
        detectedPlatform = platform.getPlatformId();

        String baseDir = System.getProperty("user.dir");
        File libDir = new File(baseDir, "lib/native/" + platform.getPlatformId());

        System.out.println("  Platform detected: " + platform.getPlatformId());
        System.out.println("  Library directory: " + libDir.getAbsolutePath());

        return libDir;
    }

    /**
     * Find the OpenBLAS library for the current platform
     */
    public static File findPlatformLibrary() {
        Platform platform = detectPlatform();

        if (platform == Platform.UNKNOWN) {
            System.err.println("ERROR: Cannot determine platform");
            return null;
        }

        File libDir = getPlatformLibraryDir();
        File libFile = new File(libDir, platform.getLibraryName());

        if (libFile.exists()) {
            System.out.println("  ✓ Found native library: " + libFile.getAbsolutePath());
            libraryPath = libFile.getParent();
            return libFile;
        } else {
            System.err.println("  ✗ Native library not found: " + libFile.getAbsolutePath());
            System.err.println("");
            System.err.println("Please follow the setup instructions in:");
            System.err.println("  " + new File(libDir, "README.md").getAbsolutePath());
            System.err.println("");
            return null;
        }
    }

    /**
     * Set up java.library.path for the detected platform
     */
    public static boolean setupLibraryPath() {
        File libFile = findPlatformLibrary();

        if (libFile == null) {
            System.err.println("ERROR: Cannot set up library path - native library not found");
            return false;
        }

        String libPath = libFile.getParent();

        // Add to java.library.path
        String currentPath = System.getProperty("java.library.path");
        String newPath;

        if (currentPath == null || currentPath.isEmpty()) {
            newPath = libPath;
        } else {
            // Check if already in path
            if (currentPath.contains(libPath)) {
                System.out.println("  ✓ Library path already set");
                return true;
            }

            String separator = System.getProperty("path.separator");
            newPath = libPath + separator + currentPath;
        }

        System.setProperty("java.library.path", newPath);
        System.out.println("  ✓ Library path updated: " + libPath);

        loaded = true;
        return true;
    }

    /**
     * Check if native libraries are available for the current platform
     */
    public static boolean isNativeAvailable() {
        return findPlatformLibrary() != null;
    }

    /**
     * Get information about the current platform and library status
     */
    public static String getStatus() {
        Platform platform = detectPlatform();
        File libFile = findPlatformLibrary();

        StringBuilder sb = new StringBuilder();
        sb.append("Platform Native Library Status:\n");
        sb.append("  Platform: ").append(platform.getPlatformId()).append("\n");
        sb.append("  Library: ").append(platform.getLibraryName()).append("\n");

        if (libFile != null && libFile.exists()) {
            sb.append("  Status: ✓ Available\n");
            sb.append("  Path: ").append(libFile.getAbsolutePath()).append("\n");
            sb.append("  Size: ").append(libFile.length() / 1024).append(" KB\n");
        } else {
            sb.append("  Status: ✗ Not Available\n");
            sb.append("  Expected path: ").append(
                new File(getPlatformLibraryDir(), platform.getLibraryName()).getAbsolutePath()
            ).append("\n");
            sb.append("  Please see setup instructions in the README.md\n");
        }

        return sb.toString();
    }

    /**
     * Print usage information
     */
    public static void printUsageInfo() {
        System.out.println("================================================================");
        System.out.println("  DESeq2 Java - Cross-Platform Native Library Setup");
        System.out.println("================================================================");
        System.out.println("");
        System.out.println(getStatus());
        System.out.println("");

        Platform platform = detectPlatform();
        if (platform == Platform.UNKNOWN || !isNativeAvailable()) {
            System.out.println("Setup Instructions:");
            System.out.println("-------------------");
            System.out.println("For detailed setup instructions for your platform, please see:");
            System.out.println("  CROSS_PLATFORM_SETUP.md");
            System.out.println("");
            System.out.println("Quick summary:");

            switch (platform) {
                case LINUX_X86_64:
                case LINUX_AARCH64:
                    System.out.println("  1. Install OpenBLAS:");
                    System.out.println("     sudo apt-get install libopenblas-dev");
                    System.out.println("  2. Copy library:");
                    System.out.println("     cp /usr/lib/.../libopenblas.so lib/native/" + platform.getPlatformId() + "/");
                    break;

                case WINDOWS_X86_64:
                    System.out.println("  1. Download OpenBLAS for Windows");
                    System.out.println("     https://github.com/OpenMathLib/OpenBLAS/releases");
                    System.out.println("  2. Extract and copy libopenblas.dll to:");
                    System.out.println("     lib/native/windows-x86_64/");
                    break;

                case OSX_X86_64:
                case OSX_AARCH64:
                    System.out.println("  1. Install via Homebrew:");
                    System.out.println("     brew install openblas");
                    System.out.println("  2. Copy library:");
                    System.out.println("     cp $(brew --prefix openblas)/lib/libopenblas.dylib \\");
                    System.out.println("        lib/native/" + platform.getPlatformId() + "/");
                    break;
            }
            System.out.println("");
        }
        System.out.println("================================================================");
    }

    /**
     * Main method for testing platform detection
     */
    public static void main(String[] args) {
        printUsageInfo();
    }
}
