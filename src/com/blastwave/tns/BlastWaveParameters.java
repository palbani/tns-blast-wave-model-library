package com.blastwave.tns;

/**
 * Parameters for the Taylor-von Neumann-Sedov blast wave solution.
 * This class encapsulates all physical and numerical parameters needed
 * to compute the self-similar blast wave solution.
 */
public class BlastWaveParameters {

    private final double gamma;           // Ratio of specific heats (adiabatic index)
    private final Geometry geometry;      // Problem geometry
    private final double energy;          // Total explosion energy [J]
    private final double ambientDensity;  // Ambient density [kg/m³]
    private final int numPoints;          // Number of spatial points for solution

    private BlastWaveParameters(Builder builder) {
        this.gamma = builder.gamma;
        this.geometry = builder.geometry;
        this.energy = builder.energy;
        this.ambientDensity = builder.ambientDensity;
        this.numPoints = builder.numPoints;
    }

    public double getGamma() {
        return gamma;
    }

    public Geometry getGeometry() {
        return geometry;
    }

    public double getEnergy() {
        return energy;
    }

    public double getAmbientDensity() {
        return ambientDensity;
    }

    public int getNumPoints() {
        return numPoints;
    }

    /**
     * Returns the strong shock density ratio: (gamma+1)/(gamma-1)
     */
    public double getShockDensityRatio() {
        return (gamma + 1.0) / (gamma - 1.0);
    }

    /**
     * Returns the strong shock velocity ratio: 2/(gamma+1)
     * This is the ratio of post-shock fluid velocity to shock velocity.
     */
    public double getShockVelocityRatio() {
        return 2.0 / (gamma + 1.0);
    }

    /**
     * Returns the strong shock pressure coefficient: 2/(gamma+1)
     */
    public double getShockPressureCoefficient() {
        return 2.0 / (gamma + 1.0);
    }

    /**
     * Returns the similarity exponent alpha for this configuration.
     */
    public double getSimilarityExponent() {
        return geometry.getSimilarityExponent();
    }

    @Override
    public String toString() {
        return String.format(
            "BlastWaveParameters[gamma=%.4f, geometry=%s, E=%.4e J, rho0=%.4e kg/m³, points=%d]",
            gamma, geometry, energy, ambientDensity, numPoints
        );
    }

    /**
     * Builder for BlastWaveParameters with validation.
     */
    public static class Builder {
        private double gamma = 1.4;              // Default: diatomic ideal gas
        private Geometry geometry = Geometry.SPHERICAL;
        private double energy = 1.0e6;           // Default: 1 MJ
        private double ambientDensity = 1.225;   // Default: air at STP
        private int numPoints = 1000;

        public Builder gamma(double gamma) {
            if (gamma <= 1.0) {
                throw new IllegalArgumentException("Gamma must be > 1.0, got: " + gamma);
            }
            this.gamma = gamma;
            return this;
        }

        public Builder geometry(Geometry geometry) {
            if (geometry == null) {
                throw new IllegalArgumentException("Geometry cannot be null");
            }
            this.geometry = geometry;
            return this;
        }

        public Builder energy(double energy) {
            if (energy <= 0) {
                throw new IllegalArgumentException("Energy must be > 0, got: " + energy);
            }
            this.energy = energy;
            return this;
        }

        public Builder ambientDensity(double ambientDensity) {
            if (ambientDensity <= 0) {
                throw new IllegalArgumentException("Ambient density must be > 0, got: " + ambientDensity);
            }
            this.ambientDensity = ambientDensity;
            return this;
        }

        public Builder numPoints(int numPoints) {
            if (numPoints < 10) {
                throw new IllegalArgumentException("Number of points must be >= 10, got: " + numPoints);
            }
            this.numPoints = numPoints;
            return this;
        }

        public BlastWaveParameters build() {
            return new BlastWaveParameters(this);
        }
    }
}
