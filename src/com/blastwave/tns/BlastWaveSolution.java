package com.blastwave.tns;

/**
 * Represents the dimensional blast wave solution at a specific time.
 * Contains the physical profiles of all flow variables as functions of radius.
 */
public class BlastWaveSolution {

    private final double time;            // Time since explosion [s]
    private final double shockRadius;     // Shock radius R(t) [m]
    private final double shockVelocity;   // Shock velocity dR/dt [m/s]
    private final double[] radius;        // Radial positions [m]
    private final double[] velocity;      // Fluid velocity v(r) [m/s]
    private final double[] density;       // Density rho(r) [kg/m³]
    private final double[] pressure;      // Pressure p(r) [Pa]
    private final double[] temperature;   // Temperature T(r) [K] (if gas constant provided)
    private final double[] soundSpeed;    // Sound speed c(r) [m/s]
    private final double[] machNumber;    // Local Mach number

    private final BlastWaveParameters params;
    private final SimilaritySolution similarity;

    public BlastWaveSolution(double time, double shockRadius, double shockVelocity,
                             double[] radius, double[] velocity, double[] density,
                             double[] pressure, double[] temperature, double[] soundSpeed,
                             double[] machNumber, BlastWaveParameters params,
                             SimilaritySolution similarity) {
        this.time = time;
        this.shockRadius = shockRadius;
        this.shockVelocity = shockVelocity;
        this.radius = radius.clone();
        this.velocity = velocity.clone();
        this.density = density.clone();
        this.pressure = pressure.clone();
        this.temperature = temperature.clone();
        this.soundSpeed = soundSpeed.clone();
        this.machNumber = machNumber.clone();
        this.params = params;
        this.similarity = similarity;
    }

    public double getTime() {
        return time;
    }

    public double getShockRadius() {
        return shockRadius;
    }

    public double getShockVelocity() {
        return shockVelocity;
    }

    public double[] getRadius() {
        return radius.clone();
    }

    public double[] getVelocity() {
        return velocity.clone();
    }

    public double[] getDensity() {
        return density.clone();
    }

    public double[] getPressure() {
        return pressure.clone();
    }

    public double[] getTemperature() {
        return temperature.clone();
    }

    public double[] getSoundSpeed() {
        return soundSpeed.clone();
    }

    public double[] getMachNumber() {
        return machNumber.clone();
    }

    public BlastWaveParameters getParameters() {
        return params;
    }

    public SimilaritySolution getSimilaritySolution() {
        return similarity;
    }

    public int size() {
        return radius.length;
    }

    /**
     * Returns the peak (post-shock) values.
     */
    public double getPeakVelocity() {
        return velocity[velocity.length - 1];
    }

    public double getPeakDensity() {
        return density[density.length - 1];
    }

    public double getPeakPressure() {
        return pressure[pressure.length - 1];
    }

    public double getPeakTemperature() {
        return temperature[temperature.length - 1];
    }

    /**
     * Computes the total energy contained in the blast wave.
     */
    public double computeTotalEnergy() {
        double energy = 0.0;
        int n = radius.length;
        int j = params.getGeometry().getSymmetryIndex();
        double gamma = params.getGamma();

        for (int i = 1; i < n; i++) {
            double dr = radius[i] - radius[i - 1];
            double rMid = 0.5 * (radius[i] + radius[i - 1]);
            double vMid = 0.5 * (velocity[i] + velocity[i - 1]);
            double rhoMid = 0.5 * (density[i] + density[i - 1]);
            double pMid = 0.5 * (pressure[i] + pressure[i - 1]);

            // Kinetic energy density
            double kinetic = 0.5 * rhoMid * vMid * vMid;

            // Internal energy density
            double internal = pMid / (gamma - 1.0);

            // Volume element
            double dV;
            switch (j) {
                case 0:
                    dV = dr;  // Planar
                    break;
                case 1:
                    dV = 2.0 * Math.PI * rMid * dr;  // Cylindrical
                    break;
                case 2:
                    dV = 4.0 * Math.PI * rMid * rMid * dr;  // Spherical
                    break;
                default:
                    dV = dr;
            }

            energy += (kinetic + internal) * dV;
        }

        return energy;
    }

    @Override
    public String toString() {
        return String.format(
            "BlastWaveSolution[t=%.4e s, R=%.4f m, Vs=%.2f m/s, Mach=%.2f]",
            time, shockRadius, shockVelocity, shockVelocity / soundSpeed[0]
        );
    }

    /**
     * Generates a formatted summary of the solution.
     */
    public String getSummary() {
        StringBuilder sb = new StringBuilder();
        sb.append("=== TNS Blast Wave Solution ===\n");
        sb.append(String.format("Time:           %.6e s\n", time));
        sb.append(String.format("Shock radius:   %.6f m\n", shockRadius));
        sb.append(String.format("Shock velocity: %.2f m/s\n", shockVelocity));
        sb.append(String.format("Peak density:   %.4f kg/m³\n", getPeakDensity()));
        sb.append(String.format("Peak pressure:  %.4e Pa\n", getPeakPressure()));
        sb.append(String.format("Peak velocity:  %.2f m/s\n", getPeakVelocity()));
        sb.append(String.format("Peak temp:      %.2f K\n", getPeakTemperature()));
        sb.append(String.format("Total energy:   %.4e J\n", computeTotalEnergy()));
        return sb.toString();
    }
}
