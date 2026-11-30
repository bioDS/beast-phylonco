package phylonco.lphy.evolution.readcountmodel;

import lphy.base.evolution.Mpileup;
import lphy.base.evolution.PileupSite;
import lphy.base.function.io.ReadMpileup;
import lphy.base.function.io.ReaderConst;
import lphy.core.io.UserDir;
import lphy.core.logger.LoggerUtils;
import lphy.core.model.Value;
import lphy.core.model.annotation.GeneratorInfo;
import lphy.core.model.annotation.ParameterInfo;
import org.apache.commons.math3.special.Gamma;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.*;

import static lphy.base.evolution.PileupSite.translateRead;
import static lphy.base.evolution.datatype.Variant.getCanonicalState;

/**
 * Reads an mpileup and applies the tumor-only candidate-site logic used by
 * SIEVE's DataFilter. The returned Mpileup contains the candidate sites only;
 * SIEVE's separate aggregated background-count output is not produced here.
 */
public class ReadMpileupDataFilter extends ReadMpileup {
    private final double configuredSeqErrRate;
    private final boolean estimateEffectiveSeqErrRate;
    private final double wildOverdispersion;
    private final double mutantOverdispersion;
    private final double mutationPrior;
    private final double lrtThreshold;
    private final int minTumorCellsToCallMutation;
    private final int minTumorCellsToPass;
    private final int minCoverage;
    private final int minAltSupport;
    private final double minAltFrequency;
    private final double meanFreqSite;

    public ReadMpileupDataFilter(
            @ParameterInfo(name = "fw", narrativeName = "effective sequencing error rate",
                    description = "Effective sequencing error rate used when ese is false (default: 0.001).", optional = true)
            Value<Double> fw,
            @ParameterInfo(name = "ww", narrativeName = "wild-type overdispersion",
                    description = "Beta-binomial concentration for wild-type and homozygous mutant likelihoods (default: 100).", optional = true)
            Value<Double> ww,
            @ParameterInfo(name = "wa", narrativeName = "mutant-type overdispersion",
                    description = "Beta-binomial concentration for the heterozygous mutant likelihood (default: 2).", optional = true)
            Value<Double> wa,
            @ParameterInfo(name = "lambda", narrativeName = "tumor mutation prior",
                    description = "Prior probability that at least one tumor cell carries the tested alternative allele (default: 0.0001).", optional = true)
            Value<Double> lambda,
            @ParameterInfo(name = "threshold", narrativeName = "mapping-artifact LRT threshold",
                    description = "Significance level for the likelihood-ratio test used to screen for mapping artifacts (default: 0.05).", optional = true)
            Value<Double> threshold,
            @ParameterInfo(name = "ese", narrativeName = "estimate effective sequencing error rate",
                    description = "Estimate the effective sequencing error rate from the input reads (default: true). Set to false to use fw.", optional = true)
            Value<Boolean> ese,
            @ParameterInfo(name = "cwm", narrativeName = "minimum mutated cells to call a site",
                    description = "Minimum number of mutated tumor cells in the alternative hypothesis (default: 2).", optional = true)
            Value<Integer> cwm,
            @ParameterInfo(name = "mnp", narrativeName = "minimum cells passing read filters",
                    description = "Minimum number of tumor cells that meet the coverage, alternative-read count, and alternative-read fraction requirements for the same allele (default: 2).", optional = true)
            Value<Integer> mnp,
            @ParameterInfo(name = "mc", narrativeName = "minimum per-cell coverage",
                    description = "Minimum usable read depth per cell at a site (default: 1).", optional = true)
            Value<Integer> mc,
            @ParameterInfo(name = "ms", narrativeName = "minimum alternative-read support",
                    description = "Minimum number of reads supporting the tested alternative allele in a cell (default: 3).", optional = true)
            Value<Integer> ms,
            @ParameterInfo(name = "mf", narrativeName = "minimum alternative-read frequency",
                    description = "Minimum fraction of usable reads supporting the tested alternative allele in a cell (default: 0).", optional = true)
            Value<Double> mf,
            @ParameterInfo(name = "mff", narrativeName = "mapping-artifact mean-frequency threshold",
                    description = "Fixed mean alternative-read fraction in the mapping-artifact null model. An allele also passes this screen if its fitted mean is at least this value (default: 0.25).", optional = true)
            Value<Double> mff,
            @ParameterInfo(name = ReaderConst.FILE,
                    description = "Path to the multisample mpileup file to filter.")
            Value<String> mpileup,
            @ParameterInfo(name = taxaParamName,
                    description = "Cell names in the same order as the sample columns in the mpileup.")
            Value<Object[]> taxaNames) {
        super(mpileup, taxaNames);
        configuredSeqErrRate = valueOr(fw, 0.001);
        estimateEffectiveSeqErrRate = ese == null || Boolean.TRUE.equals(ese.value());
        wildOverdispersion = valueOr(ww, 100.0);
        mutantOverdispersion = valueOr(wa, 2.0);
        mutationPrior = valueOr(lambda, 0.0001);
        lrtThreshold = valueOr(threshold, 0.05);
        minTumorCellsToCallMutation = valueOr(cwm, 2);
        minTumorCellsToPass = valueOr(mnp, 2);
        minCoverage = valueOr(mc, 1);
        minAltSupport = valueOr(ms, 3);
        minAltFrequency = valueOr(mf, 0.0);
        meanFreqSite = valueOr(mff, 0.25);

        if (!(configuredSeqErrRate > 0.0 && configuredSeqErrRate < 1.0))
            throw new IllegalArgumentException("fw must be between 0 and 1");
        if (!(wildOverdispersion > 0.0) || !(mutantOverdispersion > 0.0))
            throw new IllegalArgumentException("ww and wa must be positive");
        if (!(mutationPrior > 0.0 && mutationPrior < 1.0))
            throw new IllegalArgumentException("lambda must be between 0 and 1");
        if (!(lrtThreshold >= 0.0 && lrtThreshold <= 1.0))
            throw new IllegalArgumentException("threshold must be between 0 and 1");
        if (minTumorCellsToCallMutation < 1 || minTumorCellsToPass < 1 || minCoverage < 0 || minAltSupport < 0)
            throw new IllegalArgumentException("cwm, mnp, ms must be positive and mc must be non-negative");
        if (!(minAltFrequency >= 0.0 && minAltFrequency <= 1.0)
                || !(meanFreqSite > 0.0 && meanFreqSite < 1.0))
            throw new IllegalArgumentException("mf and mff must be valid frequencies");
    }

    private static double valueOr(Value<Double> value, double fallback) {
        return value == null ? fallback : value.value();
    }

    private static int valueOr(Value<Integer> value, int fallback) {
        return value == null ? fallback : value.value();
    }

    @GeneratorInfo(
            name = "readMpileupDataFilter",
            description = "Read an mpileup and identify candidate sites."
    )
    @Override
    public Value<Mpileup> apply() {
        String mpileupFile = getMpileup().value();
        Value names = getTaxaNames();
        if (names == null || names.value() == null || !(names.value() instanceof Object[] suppliedNames))
            throw new IllegalArgumentException(taxaParamName + " must be an array.");

        String[] taxaNames = new String[suppliedNames.length];
        for (int i = 0; i < suppliedNames.length; i++)
            taxaNames[i] = String.valueOf(suppliedNames[i]);

        return new Value<>(null, readAndFilterMpileup(mpileupFile, taxaNames), this);
    }

    private Mpileup readAndFilterMpileup(String mpileupFile, String[] taxaNames) {
        List<String> chromosomes = new ArrayList<>();
        List<Integer> positions = new ArrayList<>();
        List<Integer> references = new ArrayList<>();
        List<Map<String, PileupSite.CellPileupData>> selectedData = new ArrayList<>();
        int inputSites = 0;

        Path mpileupPath = Path.of(mpileupFile);
        double effectiveSeqErrRate = estimateEffectiveSeqErrRate
                ? estimateEffectiveSeqErrRate(mpileupPath, taxaNames) : configuredSeqErrRate;
        try (BufferedReader reader = Files.newBufferedReader(mpileupPath, StandardCharsets.UTF_8)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                inputSites++;
                String[] fields = line.split("\t", -1);
                if (fields.length < 3 + 3 * taxaNames.length) {
                    LoggerUtils.log.warning("Skipping malformed mpileup row with too few fields at line " + inputSites);
                    continue;
                }
                if (fields[2].isEmpty() || fields[2].equalsIgnoreCase("N"))
                    continue; // DataFilter ignores rows with an unknown reference.

                int ref;
                int position;
                try {
                    ref = getCanonicalState(fields[2]);
                    position = Integer.parseInt(fields[1]);
                } catch (RuntimeException ex) {
                    LoggerUtils.log.warning("Skipping row with invalid reference or position at line " + inputSites);
                    continue;
                }

                Map<String, PileupSite.CellPileupData> cellData = new LinkedHashMap<>();
                int[][] counts = new int[taxaNames.length][4];
                int[] coverage = new int[taxaNames.length];
                boolean malformed = false;
                for (int i = 0; i < taxaNames.length; i++) {
                    int base = 3 + i * 3;
                    try {
                        int readCount = Integer.parseInt(fields[base]);
                        String reads = fields[base + 1];
                        String mapQ = fields[base + 2];
                        if (readCount < 0) throw new NumberFormatException("negative read count");
                        PileupSite.CellPileupData datum = new PileupSite.CellPileupData(readCount, reads, mapQ);
                        cellData.put(taxaNames[i], datum);
                        counts[i] = readCounts(ref, reads);
                        coverage[i] = Math.max(0, readCount - countAmbiguousBases(reads));
                    } catch (RuntimeException ex) {
                        malformed = true;
                        break;
                    }
                }
                if (malformed) {
                    LoggerUtils.log.warning("Skipping malformed cell read data at line " + inputSites);
                    continue;
                }

                if (isCandidate(counts, coverage, ref, effectiveSeqErrRate)) {
                    chromosomes.add(fields[0]);
                    positions.add(position);
                    references.add(ref);
                    selectedData.add(cellData);
                }
            }
        } catch (FileNotFoundException | NoSuchFileException e) {
            LoggerUtils.log.severe("File not found: " + e.getMessage() + "\nCurrent working dir = " + UserDir.getUserDir());
            throw new IllegalArgumentException("Could not read mpileup " + mpileupFile, e);
        } catch (IOException e) {
            LoggerUtils.logStackTrace(e);
            throw new IllegalArgumentException("Could not read mpileup " + mpileupFile, e);
        }

        LoggerUtils.log.info("SIEVE-style candidate filter retained " + positions.size() + " of " + inputSites + " mpileup rows.");
        return new Mpileup(chromosomes.toArray(new String[0]),
                positions.stream().mapToInt(Integer::intValue).toArray(),
                references.stream().mapToInt(Integer::intValue).toArray(), selectedData);
    }

    /** Mirrors DataFilter's estimateSeqErrorRate when explicitly requested. */
    private double estimateEffectiveSeqErrRate(Path mpileupPath, String[] taxaNames) {
        long errors = 1; // DataFilter adds one pseudo-count to the numerator.
        long coverage = 0;
        try (BufferedReader reader = Files.newBufferedReader(mpileupPath, StandardCharsets.UTF_8)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] fields = line.split("\t", -1);
                if (fields.length < 3 + 3 * taxaNames.length
                        || fields[2].isEmpty() || fields[2].equalsIgnoreCase("N")) continue;
                int ref;
                try {
                    ref = getCanonicalState(fields[2]);
                    Integer.parseInt(fields[1]);
                } catch (RuntimeException ex) {
                    continue;
                }
                long rowErrors = 0;
                long rowCoverage = 0;
                boolean malformed = false;
                for (int cell = 0; cell < taxaNames.length; cell++) {
                    int col = 3 + cell * 3;
                    try {
                        int readCount = Integer.parseInt(fields[col]);
                        if (readCount < 0) throw new NumberFormatException("negative read count");
                        // DataFilter counts explicit A/C/G/T symbols in the error numerator.
                        // Reference matches encoded as '.' or ',' contribute only to depth.
                        String readsWithoutMatches = fields[col + 1].replace('.', '*').replace(',', '*');
                        rowErrors += Arrays.stream(readCounts(ref, readsWithoutMatches)).sum();
                        rowCoverage += Math.max(0, readCount - countAmbiguousBases(fields[col + 1]));
                    } catch (RuntimeException ex) {
                        malformed = true;
                        break;
                    }
                }
                // Commit counts only after all cells in the row were parsed.
                if (!malformed) {
                    errors += rowErrors;
                    coverage += rowCoverage;
                }
            }
        } catch (IOException e) {
            throw new IllegalArgumentException("Could not estimate fw from " + mpileupPath, e);
        }
        if (coverage == 0) throw new IllegalArgumentException("Cannot estimate fw from zero total coverage");
        return (double) errors / coverage;
    }

    private boolean isCandidate(int[][] counts, int[] coverage, int ref, double effectiveSeqErrRate) {
        int n = counts.length;
        if (n == 0 || minTumorCellsToCallMutation > n || minTumorCellsToPass > n) return false;
        int[][] filtered = new int[n][4];
        int[] filteredCoverage = coverage.clone();
        for (int cell = 0; cell < n; cell++) {
            if (filteredCoverage[cell] < minCoverage) {
                filteredCoverage[cell] = 0;
                continue;
            }
            filtered[cell] = counts[cell].clone();
        }

        alternativeAlleles:
        for (int alt = 0; alt < 4; alt++) {
            if (alt == ref) continue;
            int passingCells = 0;
            for (int cell = 0; cell < n; cell++) {
                int depth = filteredCoverage[cell];
                if (depth >= minCoverage && depth > 0
                        && (double) filtered[cell][alt] / depth >= minAltFrequency
                        && filtered[cell][alt] >= minAltSupport)
                    passingCells++;
            }
            if (passingCells < minTumorCellsToPass) continue;

            double[] logWild = new double[n];
            double[] logMutant = new double[n];
            for (int cell = 0; cell < n; cell++) {
                int depth = filteredCoverage[cell];
                int altCount = filtered[cell][alt];
                logWild[cell] = logBetaBinomial(altCount, depth,
                        effectiveSeqErrRate / 3.0, wildOverdispersion);
                double hetero = logBetaBinomial(altCount, depth,
                        0.5 - effectiveSeqErrRate / 3.0, mutantOverdispersion);
                double homo = logBetaBinomial(depth - altCount, depth,
                        effectiveSeqErrRate, wildOverdispersion);
                logMutant[cell] = logSumExp(hetero, homo);
            }

            double[] exactMutationCounts = new double[n + 1];
            Arrays.fill(exactMutationCounts, Double.NEGATIVE_INFINITY);
            exactMutationCounts[0] = 0.0;
            int processed = 0;
            for (int cell = 0; cell < n; cell++) {
                double[] next = new double[n + 1];
                Arrays.fill(next, Double.NEGATIVE_INFINITY);
                for (int k = 0; k <= processed + 1; k++) {
                    double wildPath = k <= processed
                            ? exactMutationCounts[k] + logWild[cell] : Double.NEGATIVE_INFINITY;
                    double mutantPath = k > 0
                            ? exactMutationCounts[k - 1] + logMutant[cell] : Double.NEGATIVE_INFINITY;
                    next[k] = logSumExp(wildPath, mutantPath);
                }
                exactMutationCounts = next;
                processed++;
            }

            double logH0 = exactMutationCounts[0] + Math.log1p(-mutationPrior);
            double bestAlternative = Double.NEGATIVE_INFINITY;
            double logH1BelowCallThreshold = Double.NEGATIVE_INFINITY;
            double logH1AtOrAboveCallThreshold = Double.NEGATIVE_INFINITY;
            for (int k = 1; k <= n; k++) {
                double logH1k = exactMutationCounts[k] + Math.log(mutationPrior)
                        + logChoose(n, k) - Math.log(2.0 * k - 1.0) - logChoose(2 * n, 2 * k);
                if (logH1k >= bestAlternative)
                    bestAlternative = logH1k;
                else if (bestAlternative + Math.log(n) < logH0)
                    continue alternativeAlleles;

                if (k < minTumorCellsToCallMutation)
                    logH1BelowCallThreshold = logSumExp(logH1BelowCallThreshold, logH1k);
                else
                    logH1AtOrAboveCallThreshold = logSumExp(logH1AtOrAboveCallThreshold, logH1k);
            }
            logH0 = logSumExp(logH0, logH1BelowCallThreshold);
            if (!(logH1AtOrAboveCallThreshold > logH0)) continue;

            List<int[]> testCounts = new ArrayList<>();
            for (int cell = 0; cell < n; cell++) {
                if (logWild[cell] < logMutant[cell])
                    testCounts.add(new int[]{counts[cell][alt], coverage[cell]});
            }
            if (passesMappingArtifactLrt(testCounts)) return true;
        }
        return false;
    }

    private boolean passesMappingArtifactLrt(List<int[]> counts) {
        if (counts.isEmpty()) return false;
        double[] freeFit = fitMappingArtifactModel(counts, new double[]{0.05, 5.0}, 0.001, 0.999);
        double[] fixedFit = fitMappingArtifactModel(counts, new double[]{meanFreqSite, 2.0},
                meanFreqSite, meanFreqSite);
        double freeLogLikelihood = betaBinomialLogLikelihood(counts, freeFit[0], freeFit[1]);
        double fixedLogLikelihood = betaBinomialLogLikelihood(counts, fixedFit[0], fixedFit[1]);

        if (fixedLogLikelihood > freeLogLikelihood) return true;
        double statistic = Math.max(0.0, -2.0 * (fixedLogLikelihood - freeLogLikelihood));
        // For chi-square with one degree of freedom, the upper-tail probability is erfc(sqrt(x/2)).
        double pValue = Gamma.regularizedGammaQ(0.5, statistic / 2.0);
        return pValue > lrtThreshold || freeFit[0] >= meanFreqSite;
    }

    /**
     * Box constrained BFGS on the original mean and dispersion scales.
     * A fixed mean is represented by equal bounds on that coordinate.
     */
    private double[] fitMappingArtifactModel(List<int[]> counts, double[] point,
                                             double lowerMean, double upperMean) {
        double[] lower = {lowerMean, 0.1};
        double[] upper = {upperMean, 10000.0};
        double[][] inverse = {{1, 0}, {0, 1}};
        double value = betaBinomialLogLikelihood(counts, point[0], point[1]);
        double[] gradient = mappingArtifactGradient(counts, point);

        for (int iteration = 0; iteration < 2000; iteration++) {
            double[] projected = gradient.clone();
            for (int j = 0; j < 2; j++) {
                if (lower[j] == upper[j] || (point[j] <= lower[j] && gradient[j] < 0)
                        || (point[j] >= upper[j] && gradient[j] > 0))
                    projected[j] = 0;
            }
            if (projected[0] == 0 && projected[1] == 0) break;

            double[] direction = {
                    inverse[0][0] * projected[0] + inverse[0][1] * projected[1],
                    inverse[1][0] * projected[0] + inverse[1][1] * projected[1]
            };
            for (int j = 0; j < 2; j++)
                if (projected[j] == 0) direction[j] = 0;
            if (dot(direction, projected) <= 0) direction = projected;

            double[] next = new double[2];
            double nextValue = value;
            boolean accepted = false;
            for (double step = 1.0; step >= 1e-16; step *= 0.5) {
                for (int j = 0; j < 2; j++)
                    next[j] = Math.max(lower[j], Math.min(upper[j], point[j] + step * direction[j]));
                double slope = gradient[0] * (next[0] - point[0])
                        + gradient[1] * (next[1] - point[1]);
                if (slope <= 0) continue;
                nextValue = betaBinomialLogLikelihood(counts, next[0], next[1]);
                if (nextValue >= value + 0.01 * slope) {
                    accepted = true;
                    break;
                }
            }
            if (!accepted) break;
            if (Math.abs(nextValue - value) < 1e-7) return next;

            double[] nextGradient = mappingArtifactGradient(counts, next);
            double[] displacement = {next[0] - point[0], next[1] - point[1]};
            // For maximization, update with the change in the negative gradient.
            double[] change = {gradient[0] - nextGradient[0], gradient[1] - nextGradient[1]};
            double curvature = dot(change, displacement);
            if (curvature > 0) {
                double[] product = {
                        inverse[0][0] * change[0] + inverse[0][1] * change[1],
                        inverse[1][0] * change[0] + inverse[1][1] * change[1]
                };
                double scale = (1 + dot(change, product) / curvature) / curvature;
                for (int j = 0; j < 2; j++)
                    for (int k = 0; k < 2; k++)
                        inverse[j][k] += scale * displacement[j] * displacement[k]
                                - (product[j] * displacement[k] + displacement[j] * product[k]) / curvature;
            }
            point = next;
            value = nextValue;
            gradient = nextGradient;
        }
        return point;
    }

    private static double dot(double[] left, double[] right) {
        return left[0] * right[0] + left[1] * right[1];
    }

    private static double[] mappingArtifactGradient(List<int[]> counts, double[] point) {
        double mean = point[0];
        double dispersion = point[1];
        double alpha = mean * dispersion;
        double beta = (1.0 - mean) * dispersion;
        double[] gradient = new double[2];
        for (int[] count : counts) {
            double a = Gamma.digamma(count[0] + alpha) - Gamma.digamma(alpha);
            double b = Gamma.digamma(count[1] - count[0] + beta) - Gamma.digamma(beta);
            gradient[0] += dispersion * (a - b);
            gradient[1] += mean * a + (1.0 - mean) * b
                    + Gamma.digamma(dispersion) - Gamma.digamma(count[1] + dispersion);
        }
        return gradient;
    }

    private double betaBinomialLogLikelihood(List<int[]> counts, double mean, double overdispersion) {
        double result = 0.0;
        for (int[] count : counts)
            result += logBetaBinomial(count[0], count[1], mean, overdispersion);
        return result;
    }

    private double logBetaBinomial(int successes, int depth, double mean, double overdispersion) {
        if (depth <= 0) return 0.0;
        double alpha = mean * overdispersion;
        double beta = (1.0 - mean) * overdispersion;
        return Gamma.logGamma(depth + 1.0) - Gamma.logGamma(successes + 1.0)
                - Gamma.logGamma(depth - successes + 1.0)
                + Gamma.logGamma(successes + alpha) + Gamma.logGamma(depth - successes + beta)
                - Gamma.logGamma(depth + overdispersion) + Gamma.logGamma(overdispersion)
                - Gamma.logGamma(alpha) - Gamma.logGamma(beta);
    }

    private static double logChoose(int n, int k) {
        return Gamma.logGamma(n + 1.0) - Gamma.logGamma(k + 1.0) - Gamma.logGamma(n - k + 1.0);
    }

    private static double logSumExp(double a, double b) {
        if (Double.isInfinite(a)) return b;
        if (Double.isInfinite(b)) return a;
        double max = Math.max(a, b);
        return max + Math.log(Math.exp(a - max) + Math.exp(b - max));
    }

    private static int[] readCounts(int ref, String reads) {
        String[] fields = translateRead(ref, reads).split(":");
        int[] counts = new int[4];
        for (int i = 0; i < counts.length; i++)
            counts[i] = Integer.parseInt(fields[i].substring(1));
        return counts;
    }

    /** Mirrors DataFilter's subtraction of ambiguous nucleotide symbols from mpileup depth. */
    private static int countAmbiguousBases(String reads) {
        int count = 0;
        for (int i = 0; i < reads.length(); i++) {
            char c = reads.charAt(i);
            if (c == '^') {
                i++; // Skip the following mapping-quality character.
            } else if (c == '$') {
                continue;
            } else if (c == '+' || c == '-') {
                int j = i + 1;
                int length = 0;
                while (j < reads.length() && Character.isDigit(reads.charAt(j))) {
                    length = length * 10 + (reads.charAt(j) - '0');
                    j++;
                }
                i = j + length - 1;
            } else if (Character.isLetter(c) && "ACGTacgt".indexOf(c) < 0) {
                count++;
            }
        }
        return count;
    }
}
