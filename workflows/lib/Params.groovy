/*
 * Shared parameter helpers, auto-loaded by Nextflow from <projectDir>/lib.
 *
 * Why this exists: a boolean given on the command line arrives as a STRING.
 * `--strict_validation false` therefore evaluates as the truthy string "false" in a Groovy
 * conditional, silently inverting the user's setting. Every boolean parameter must be read
 * through Params.bool(). Never write `params.x ? ... : ...` for a user-settable flag.
 */
class Params {

    static final List TRUE_WORDS  = ['true', 't', 'yes', 'y', 'on', '1']
    static final List FALSE_WORDS = ['false', 'f', 'no', 'n', 'off', '0', '', 'null', 'none']

    /** Robust truthiness for a parameter that may be a Boolean, a String or null. */
    static boolean bool(value, boolean fallback = false) {
        if (value == null) return fallback
        if (value instanceof Boolean) return value
        if (value instanceof Number) return value != 0
        String s = value.toString().trim().toLowerCase()
        if (s in TRUE_WORDS) return true
        if (s in FALSE_WORDS) return false
        throw new IllegalArgumentException(
            "not a boolean: '${value}' (use true/false)" as String)
    }

    /** 'True'/'False' for interpolation into an inline Python snippet. */
    static String py(value, boolean fallback = false) {
        bool(value, fallback) ? 'True' : 'False'
    }

    /** The flag, or an empty string, for interpolation into a shell command line. */
    static String flag(value, String flagText, boolean fallback = false) {
        bool(value, fallback) ? flagText : ''
    }

    /** Fail fast on a parameter that looks like a mistyped boolean. */
    static void validateBooleans(Map params, List names) {
        names.each { n ->
            try { bool(params[n]) }
            catch (IllegalArgumentException e) {
                throw new IllegalArgumentException("--${n}: ${e.message}" as String)
            }
        }
    }
}
