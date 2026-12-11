package abyss.lphy;

import cern.colt.bitvector.BitVector;
import lphy.core.logger.LoggerUtils;
import lphy.core.model.Generator;
import lphy.core.model.Value;

/**
 * ported from beast1 to BEAST_CLASSIC - author: Marc Suchard
 * @author dkuh004
 *         Date: Sep 18, 2011
 *         Time: 6:14:07 PM
 */
public interface SVS {

    class Utils {

        /**
         * The message both the LPhy generators and the LPhyBEAST converters use when SVS rate indicators
         * are sampled from something other than {@link ConnectedSVS}.
         */
        public static String noSVSPriorMessage(String generatorName, Value<Boolean[]> indicators) {
            String id = indicators.getId() == null ? "indicators" : indicators.getId();
            return generatorName + ": the rate indicators " + id + " are estimated but are not drawn from " +
                    "ConnectedSVS, so the analysis has no SVSPrior to keep the rate graph strongly connected.\n" +
                    "  Nothing then rejects a Q matrix whose states are unreachable: its transition " +
                    "probabilities are not a valid distribution (entries outside [0,1]) and the likelihood is " +
                    "silently wrong rather than rejected.\n" +
                    "  Draw the indicators from ConnectedSVS instead, which converts to abyss.distributions.SVSPrior:\n" +
                    "    " + id + " ~ ConnectedSVS(states=K, symmetric=false);";
        }

        /**
         * Warn, at LPhy level, when SVS rate indicators come from anything but {@link ConnectedSVS}.
         * A fixed indicator array (no generator) is left alone: nothing samples it, so there is no
         * disconnected state to visit.
         */
        public static void warnIfNotConnectedSVS(String generatorName, Value<Boolean[]> indicators) {
            if (indicators == null) return;
            if (fromConnectedSVS(indicators)) return;
            LoggerUtils.log.warning(noSVSPriorMessage(generatorName, indicators));
        }

        /**
         * Refuse, at conversion time, indicators that come from anything but {@link ConnectedSVS}: the XML
         * would have no SVSPrior, so the MCMC could reach a rate matrix with invalid transition
         * probabilities.  A fixed indicator array is left alone, as in
         * {@link #warnIfNotConnectedSVS(String, Value)}.
         */
        public static void requireConnectedSVS(String generatorName, Value<Boolean[]> indicators) {
            if (indicators == null) return;
            if (fromConnectedSVS(indicators)) return;
            throw new IllegalArgumentException(noSVSPriorMessage(generatorName, indicators));
        }

        /**
         * true when nothing samples the indicators, or when ConnectedSVS does.
         * Fixed means not random, not "no generator": e.g. rep(element=true, times=dim) has a generator.
         */
        private static boolean fromConnectedSVS(Value<Boolean[]> indicators) {
            if (!indicators.isRandom()) return true;
            Generator<Boolean[]> generator = indicators.getGenerator();
            return generator instanceof ConnectedSVS;
        }

        public static boolean connectedAndWellConditioned(double[] probability) {
            for(double prob : probability) {
                if(prob < tolerance || prob >= 1.0) {
                    return false;
                }
            }
            return true;
        }

        public static void setTolerance(double newTolerance) {
            tolerance = newTolerance;
        }

        public static double getTolerance() {
            return tolerance;
        }

        /* Determines if the graph is strongly connected, such that there exists
        * a directed path from any vertex to any other vertex
        *
        */
        public static boolean isStronglyConnected(Boolean[] indicatorValues, int dim, boolean reversible) {
            BitVector visited = new BitVector(dim);
            boolean connected = true;
            for (int i = 0; i < dim && connected; i++) { //TODO optimise so doesn't have to check connectivity from every node
                visited.clear();
                depthFirstSearch(i, visited, indicatorValues, dim, reversible);
                connected = visited.cardinality() == dim;
            }
            return connected;
        }

        private static boolean hasEdge(int i, int j, Boolean[] indicatorValues,
                                       int dim, boolean reversible) {
            return i != j && indicatorValues[getEntry(i, j, dim, reversible)];
        }

        private static int getEntry(int i, int j, int dim, boolean reversible) {
            if (reversible) {
                if (j < i) {
                    return getEntry(j,i,dim,reversible);
                }
                int entry = i * dim - i * (i + 1) / 2 + j - 1 -i;
                return entry;
            }

            int entry = i * (dim - 1) + j;
            if (j > i)
                entry--;
            return entry;
        }

        private static void depthFirstSearch(int node, BitVector visited, Boolean[] indicatorValues,
                                             int dim, boolean reversible) {
            visited.set(node);
            for (int v = 0; v < dim; v++) {
                if (hasEdge(node, v, indicatorValues, dim, reversible) && !visited.get(v))
                    depthFirstSearch(v, visited, indicatorValues, dim, reversible);
            }
        }

        private static double defaultExpectedMutations = 1.0;
        private static double tolerance = 1E-20;
    }
    
}   // interface BSSVS

