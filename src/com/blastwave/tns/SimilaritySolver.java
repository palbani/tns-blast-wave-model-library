package com.blastwave.tns;

/**
 * Solves the self-similar ODEs for the Taylor-von Neumann-Sedov blast wave.
 *
 * The solution uses the standard Sedov parameterization where the similarity
 * variable xi = r/R(t) ranges from 0 (center) to 1 (shock front).
 *
 * The dimensionless variables are:
 * - V = v / (dR/dt) = v / V_s, fluid velocity / shock velocity
 * - G = rho / rho_0, density ratio
 * - Z = p / (rho_0 * V_s^2), dimensionless pressure
 *
 * At the strong shock (xi = 1), the Rankine-Hugoniot conditions give:
 * - V_1 = 2 / (gamma + 1)
 * - G_1 = (gamma + 1) / (gamma - 1)
 * - Z_1 = 2 / (gamma + 1)
 */
public class SimilaritySolver {

    private final BlastWaveParameters params;
    private final double gamma;
    private final int j;  // Symmetry index: 0=planar, 1=cylindrical, 2=spherical
    private final double alpha;

    // Tolerance for ODE integration
    private static final double TOLERANCE = 1e-12;
    private static final double MIN_XI = 1e-6;

    public SimilaritySolver(BlastWaveParameters params) {
        this.params = params;
        this.gamma = params.getGamma();
        this.j = params.getGeometry().getSymmetryIndex();
        this.alpha = params.getSimilarityExponent();
    }

    /**
     * Computes the similarity solution by integrating from the shock inward.
     */
    public SimilaritySolution solve() {
        int n = params.getNumPoints();

        // Arrays to store solution
        double[] xi = new double[n];
        double[] V = new double[n];
        double[] G = new double[n];
        double[] Z = new double[n];

        // Boundary conditions at shock (xi = 1) from Rankine-Hugoniot
        double V1 = 2.0 / (gamma + 1.0);
        double G1 = (gamma + 1.0) / (gamma - 1.0);
        double Z1 = 2.0 / (gamma + 1.0);

        // Initialize at shock
        xi[n - 1] = 1.0;
        V[n - 1] = V1;
        G[n - 1] = G1;
        Z[n - 1] = Z1;

        // Step size for integration (going backwards from shock to center)
        double dxi = (1.0 - MIN_XI) / (n - 1);

        // Integrate inward using adaptive Runge-Kutta
        for (int i = n - 2; i >= 0; i--) {
            xi[i] = 1.0 - (n - 1 - i) * dxi;
            if (xi[i] < MIN_XI) xi[i] = MIN_XI;

            double h = xi[i] - xi[i + 1];  // Negative step (going inward)

            double[] state = {V[i + 1], G[i + 1], Z[i + 1]};
            double[] newState = rungeKuttaStep(xi[i + 1], state, h);

            V[i] = newState[0];
            G[i] = newState[1];
            Z[i] = newState[2];

            // Ensure physical bounds with smooth limiting
            if (G[i] < 1.0) G[i] = 1.0;
            if (Z[i] < 0.0) Z[i] = 0.0;
            if (V[i] < 0.0) V[i] = 0.0;
        }

        // Compute energy integral for normalization
        double energyIntegral = computeEnergyIntegral(xi, V, G, Z);

        return new SimilaritySolution(xi, V, G, Z, alpha, energyIntegral);
    }

    /**
     * 4th-order Runge-Kutta step for the similarity ODE system.
     */
    private double[] rungeKuttaStep(double xi, double[] state, double h) {
        double[] k1 = derivatives(xi, state);

        double[] state2 = new double[3];
        for (int i = 0; i < 3; i++) state2[i] = state[i] + 0.5 * h * k1[i];
        double[] k2 = derivatives(xi + 0.5 * h, clampState(state2));

        double[] state3 = new double[3];
        for (int i = 0; i < 3; i++) state3[i] = state[i] + 0.5 * h * k2[i];
        double[] k3 = derivatives(xi + 0.5 * h, clampState(state3));

        double[] state4 = new double[3];
        for (int i = 0; i < 3; i++) state4[i] = state[i] + h * k3[i];
        double[] k4 = derivatives(xi + h, clampState(state4));

        double[] result = new double[3];
        for (int i = 0; i < 3; i++) {
            result[i] = state[i] + h * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) / 6.0;
        }
        return result;
    }

    private double[] clampState(double[] state) {
        double[] clamped = new double[3];
        clamped[0] = Math.max(0.0, state[0]);  // V >= 0
        clamped[1] = Math.max(1.0, state[1]);  // G >= 1
        clamped[2] = Math.max(0.0, state[2]);  // Z >= 0
        return clamped;
    }

    /**
     * Computes the derivatives dV/dxi, dG/dxi, dZ/dxi for the similarity ODEs.
     *
     * Uses the Sedov similarity equations for a self-similar blast wave.
     * The equations are derived from mass, momentum, and energy conservation
     * in the self-similar coordinate system.
     */
    private double[] derivatives(double xi, double[] state) {
        double V = Math.max(state[0], TOLERANCE);
        double G = Math.max(state[1], 1.0);
        double Z = Math.max(state[2], TOLERANCE);

        // Avoid singularities near center
        if (xi < MIN_XI) xi = MIN_XI;

        // Dimensionless sound speed squared: c^2/Vs^2 = gamma * p / (rho * Vs^2) = gamma * Z / G
        double c2 = gamma * Z / G;

        // Relative velocity in similarity coordinates: (v - r/t) / Vs = V - xi/alpha
        // But since we use V = v/Vs and the shock moves as R ~ t^alpha,
        // the characteristic velocity is (V - xi)
        double lambda = V - xi;

        // Denominator: appears in characteristic analysis
        // Related to (u - c)(u + c) where u is the relative velocity
        double denom = lambda * lambda - c2;

        // Regularize near sonic point
        if (Math.abs(denom) < TOLERANCE) {
            denom = Math.signum(denom) * TOLERANCE;
            if (denom == 0) denom = TOLERANCE;
        }

        // The Sedov ODEs in standard form:
        // These come from combining the Euler equations with the self-similar ansatz

        double dVdxi, dGdxi, dZdxi;

        if (j == 0) {
            // Planar case (j=0): simpler equations without geometric source terms
            // The flow behind a planar strong shock
            double numer_V = lambda * (1.0 - 2.0 * V / alpha);
            dVdxi = numer_V / denom;

            // Mass conservation: d/dxi(G * lambda) = 0 in Lagrangian sense
            // Combined with self-similarity: G changes with compression
            double numer_G = G * (dVdxi - (1.0 - 2.0 * V / alpha)) / lambda;
            dGdxi = -numer_G;

            // Adiabatic relation: p/rho^gamma = const on streamlines
            dZdxi = gamma * (Z / G) * dGdxi;
        } else {
            // Cylindrical (j=1) or Spherical (j=2) case
            // Geometric divergence adds source terms

            // Geometric factor from div(r^j * rho * u)
            double geomV = j * V / xi;
            double geomFactor = j * V * c2 / (xi * lambda);

            // Velocity equation with geometric source
            double numer_V = lambda * (1.0 - 2.0 * V / alpha) - geomFactor;
            dVdxi = numer_V / denom;

            // Mass conservation with divergence
            double massSource = (1.0 - 2.0 * V / alpha) - dVdxi - geomV;
            dGdxi = -G * massSource / lambda;

            // Adiabatic relation
            dZdxi = gamma * (Z / G) * dGdxi;
        }

        // Check for NaN and replace with zero (near singularities)
        if (Double.isNaN(dVdxi) || Double.isInfinite(dVdxi)) dVdxi = 0.0;
        if (Double.isNaN(dGdxi) || Double.isInfinite(dGdxi)) dGdxi = 0.0;
        if (Double.isNaN(dZdxi) || Double.isInfinite(dZdxi)) dZdxi = 0.0;

        return new double[]{dVdxi, dGdxi, dZdxi};
    }

    /**
     * Computes the dimensionless energy integral.
     * The total energy in the blast wave is:
     * E = integral of (0.5 * rho * v^2 + p/(gamma-1)) * dV
     *
     * In similarity variables, this becomes:
     * E = rho_0 * Vs^2 * R^(j+1) * I
     * where I is the dimensionless integral computed here.
     */
    private double computeEnergyIntegral(double[] xi, double[] V, double[] G, double[] Z) {
        double integral = 0.0;
        int n = xi.length;

        for (int i = 1; i < n; i++) {
            double dxi = xi[i] - xi[i - 1];
            double xiMid = 0.5 * (xi[i] + xi[i - 1]);
            double VMid = 0.5 * (V[i] + V[i - 1]);
            double GMid = 0.5 * (G[i] + G[i - 1]);
            double ZMid = 0.5 * (Z[i] + Z[i - 1]);

            // Skip invalid values
            if (Double.isNaN(VMid) || Double.isNaN(GMid) || Double.isNaN(ZMid)) {
                continue;
            }

            // Kinetic energy density (dimensionless): 0.5 * G * V^2
            double kinetic = 0.5 * GMid * VMid * VMid;

            // Internal energy density (dimensionless): Z / (gamma - 1)
            double internal = ZMid / (gamma - 1.0);

            // Geometric factor: xi^j for the volume element in j+1 dimensions
            double geomFactor = Math.pow(xiMid, j);

            integral += (kinetic + internal) * geomFactor * dxi;
        }

        // Multiply by geometric constant for full volume
        double geomConst;
        switch (j) {
            case 0:
                geomConst = 2.0;  // Planar: symmetric about origin
                break;
            case 1:
                geomConst = 2.0 * Math.PI;  // Cylindrical: 2*pi*r*dr
                break;
            case 2:
                geomConst = 4.0 * Math.PI;  // Spherical: 4*pi*r^2*dr
                break;
            default:
                geomConst = 1.0;
        }

        return geomConst * integral;
    }
}
