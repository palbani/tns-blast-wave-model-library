package com.blastwave.tns;

/**
 * Represents the dimensionless similarity solution for the TNS blast wave.
 * All quantities are functions of the similarity variable xi = r/R(t),
 * where R(t) is the shock radius.
 */
public class SimilaritySolution {

    private final double[] xi;      // Similarity variable [0, 1]
    private final double[] V;       // Dimensionless velocity: v / (dR/dt)
    private final double[] G;       // Density ratio: rho / rho_0
    private final double[] Z;       // Dimensionless pressure: p / (rho_0 * (dR/dt)^2)
    private final double alpha;     // Similarity exponent
    private final double energyIntegral;  // Dimensionless energy integral

    public SimilaritySolution(double[] xi, double[] V, double[] G, double[] Z,
                              double alpha, double energyIntegral) {
        this.xi = xi.clone();
        this.V = V.clone();
        this.G = G.clone();
        this.Z = Z.clone();
        this.alpha = alpha;
        this.energyIntegral = energyIntegral;
    }

    public double[] getXi() {
        return xi.clone();
    }

    public double[] getV() {
        return V.clone();
    }

    public double[] getG() {
        return G.clone();
    }

    public double[] getZ() {
        return Z.clone();
    }

    public double getAlpha() {
        return alpha;
    }

    public double getEnergyIntegral() {
        return energyIntegral;
    }

    public int size() {
        return xi.length;
    }

    /**
     * Interpolates the dimensionless velocity V at a given xi value.
     */
    public double interpolateV(double xiValue) {
        return interpolate(xi, V, xiValue);
    }

    /**
     * Interpolates the density ratio G at a given xi value.
     */
    public double interpolateG(double xiValue) {
        return interpolate(xi, G, xiValue);
    }

    /**
     * Interpolates the dimensionless pressure Z at a given xi value.
     */
    public double interpolateZ(double xiValue) {
        return interpolate(xi, Z, xiValue);
    }

    private double interpolate(double[] x, double[] y, double xVal) {
        if (xVal <= x[0]) return y[0];
        if (xVal >= x[x.length - 1]) return y[y.length - 1];

        // Binary search for interval
        int lo = 0, hi = x.length - 1;
        while (hi - lo > 1) {
            int mid = (lo + hi) / 2;
            if (x[mid] > xVal) {
                hi = mid;
            } else {
                lo = mid;
            }
        }

        // Linear interpolation
        double t = (xVal - x[lo]) / (x[hi] - x[lo]);
        return y[lo] + t * (y[hi] - y[lo]);
    }
}
