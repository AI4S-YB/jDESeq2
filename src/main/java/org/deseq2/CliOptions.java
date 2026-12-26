package org.deseq2;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Set;
import java.util.TreeSet;

/**
 * Every entry point refuses a {@code -Ddeseq2.*} option it does not read
 * instead of ignoring it, so a misspelled, unsupported or misplaced option
 * cannot pass unnoticed. Options are matched by name only; each entry point
 * validates the values where it reads them.
 */
public final class CliOptions {
    private CliOptions() {
    }

    /** Switches read by the analysis classes underneath every entry point:
     *  the arithmetic profile, developer dumps and the coverage counter. */
    public static final String[] ENGINE = {"deseq2.glibcexp", "deseq2.qrsolve", "deseq2.debug.gene",
            "deseq2.debug.grid", "deseq2.debug.optim", "deseq2.debug.mckl", "deseq2.dump.decisions",
            "deseq2.rdist.coverage"};

    /** Throws for every set option the entry point does not read. */
    public static void check(String entry, String... accepted) {
        List<String> bad = unsupported(accepted);
        if (!bad.isEmpty()) {
            throw new IllegalArgumentException(message(entry, bad, accepted));
        }
    }

    /** The offending system properties in name order; an annotation says why. */
    public static List<String> unsupported(String... accepted) {
        TreeSet<String> known = new TreeSet<>(Arrays.asList(ENGINE));
        known.addAll(Arrays.asList(accepted));
        List<String> bad = new ArrayList<>();
        for (String name : new TreeSet<>(System.getProperties().stringPropertyNames())) {
            String lower = name.toLowerCase(Locale.ROOT);
            if (lower.startsWith("deseq2.")) {
                if (!known.contains(name)) {
                    String exact = spelled(lower, known);
                    bad.add(exact == null ? name : name + " (wrong case, use " + exact + ")");
                }
            } else if (lower.startsWith("deseq2") || lower.startsWith("desq")) {
                bad.add(name + " (misspelled option prefix, use deseq2.)");
            }
        }
        return bad;
    }

    /** The known option whose name is the given one ignoring case, else null. */
    private static String spelled(String lower, Set<String> known) {
        for (String option : known) {
            if (option.toLowerCase(Locale.ROOT).equals(lower)) {
                return option;
            }
        }
        return null;
    }

    /** The refusal text: the offending options, then the ones the entry reads. */
    public static String message(String entry, List<String> bad, String... accepted) {
        TreeSet<String> known = new TreeSet<>(Arrays.asList(ENGINE));
        known.addAll(Arrays.asList(accepted));
        return "Unsupported option" + (bad.size() == 1 ? "" : "s") + " for " + entry + ": " + flags(bad)
                + ". Options read here: " + flags(new ArrayList<>(known)) + ".";
    }

    private static String flags(List<String> names) {
        StringBuilder text = new StringBuilder();
        for (int i = 0; i < names.size(); i++) {
            text.append(i == 0 ? "" : ", ").append("-D").append(names.get(i));
        }
        return text.toString();
    }

    /** Those of the given option names that are set, in the given order. */
    public static List<String> present(String... names) {
        List<String> set = new ArrayList<>();
        for (String name : names) {
            if (System.getProperty(name) != null) {
                set.add(name);
            }
        }
        return set;
    }
}
