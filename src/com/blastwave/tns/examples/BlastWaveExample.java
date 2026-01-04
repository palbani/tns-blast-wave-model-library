package com.blastwave.tns.examples;

import com.blastwave.tns.*;

/**
 * Example demonstrating the use of the TNS Blast Wave library.
 * This example computes blast wave solutions for various scenarios.
 */
public class BlastWaveExample {

    public static void main(String[] args) {
        System.out.println("=== Taylor-von Neumann-Sedov Blast Wave Library ===\n");

        // Example 1: Spherical explosion in air
        sphericalExplosionExample();

        System.out.println("\n" + "=".repeat(60) + "\n");

        // Example 2: Different geometries comparison
        geometryComparisonExample();

        System.out.println("\n" + "=".repeat(60) + "\n");

        // Example 3: Time evolution
        timeEvolutionExample();

        System.out.println("\n" + "=".repeat(60) + "\n");

        // Example 4: Planar blast wave (1D)
        planarBlastWaveExample();
    }

    /**
     * Example 1: Spherical explosion - typical air blast scenario.
     */
    private static void sphericalExplosionExample() {
        System.out.println("Example 1: Spherical Explosion (1 kg TNT equivalent)");
        System.out.println("-".repeat(50));

        // Parameters for 1 kg TNT explosion in air at sea level
        BlastWaveParameters params = new BlastWaveParameters.Builder()
                .gamma(1.4)                                      // Diatomic gas (air)
                .geometry(Geometry.SPHERICAL)                    // Point explosion
                .energy(PhysicalConstants.JOULES_PER_KILOGRAM_TNT) // 1 kg TNT
                .ambientDensity(PhysicalConstants.ATM_DENSITY)   // Sea level air
                .numPoints(500)
                .build();

        System.out.println("Parameters: " + params);

        // Create the model
        TNSBlastWaveModel model = new TNSBlastWaveModel(params);

        // Solve at t = 1 millisecond
        double time = 0.001; // 1 ms
        BlastWaveSolution solution = model.solve(time);

        // Print summary
        System.out.println("\nSolution at t = 1 ms:");
        System.out.println(solution.getSummary());

        // Print some specific values
        System.out.println("Post-shock conditions:");
        System.out.printf("  Density ratio: %.2f (theory: %.2f)%n",
                solution.getPeakDensity() / PhysicalConstants.ATM_DENSITY,
                (params.getGamma() + 1) / (params.getGamma() - 1));
        System.out.printf("  Overpressure:  %.2f atm%n",
                solution.getPeakPressure() / PhysicalConstants.ATM_PRESSURE);
    }

    /**
     * Example 2: Compare solutions for different geometries.
     */
    private static void geometryComparisonExample() {
        System.out.println("Example 2: Geometry Comparison");
        System.out.println("-".repeat(50));

        double energy = 1.0e6; // 1 MJ
        double time = 0.01;    // 10 ms

        for (Geometry geom : Geometry.values()) {
            BlastWaveParameters params = new BlastWaveParameters.Builder()
                    .gamma(1.4)
                    .geometry(geom)
                    .energy(energy)
                    .ambientDensity(1.225)
                    .numPoints(200)
                    .build();

            TNSBlastWaveModel model = new TNSBlastWaveModel(params);
            BlastWaveSolution solution = model.solve(time);

            System.out.printf("%s (j=%d, alpha=%.3f):%n",
                    geom, geom.getSymmetryIndex(), geom.getSimilarityExponent());
            System.out.printf("  Shock radius:   %.4f m%n", solution.getShockRadius());
            System.out.printf("  Shock velocity: %.2f m/s%n", solution.getShockVelocity());
            System.out.printf("  Peak pressure:  %.2e Pa%n", solution.getPeakPressure());
            System.out.println();
        }
    }

    /**
     * Example 3: Time evolution of the blast wave.
     */
    private static void timeEvolutionExample() {
        System.out.println("Example 3: Time Evolution of Spherical Blast");
        System.out.println("-".repeat(50));

        BlastWaveParameters params = new BlastWaveParameters.Builder()
                .gamma(1.4)
                .geometry(Geometry.SPHERICAL)
                .energy(1.0e9)  // 1 GJ ≈ 0.24 tons TNT
                .ambientDensity(1.225)
                .numPoints(200)
                .build();

        TNSBlastWaveModel model = new TNSBlastWaveModel(params);

        System.out.printf("%-12s %-12s %-14s %-14s %-12s%n",
                "Time (ms)", "R (m)", "V_s (m/s)", "P_peak (kPa)", "Mach");
        System.out.println("-".repeat(65));

        double[] times = {0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0};
        for (double t_ms : times) {
            double t = t_ms * 1e-3;
            BlastWaveSolution sol = model.solve(t);

            double machNumber = sol.getShockVelocity() /
                    PhysicalConstants.soundSpeedInAir(PhysicalConstants.ATM_TEMPERATURE);

            System.out.printf("%-12.1f %-12.4f %-14.2f %-14.2f %-12.2f%n",
                    t_ms,
                    sol.getShockRadius(),
                    sol.getShockVelocity(),
                    sol.getPeakPressure() / 1000.0,
                    machNumber);
        }
    }

    /**
     * Example 4: Planar (1D) blast wave.
     */
    private static void planarBlastWaveExample() {
        System.out.println("Example 4: Planar (1D) Blast Wave");
        System.out.println("-".repeat(50));

        // For planar geometry, energy is per unit area [J/m²]
        BlastWaveParameters params = new BlastWaveParameters.Builder()
                .gamma(1.4)
                .geometry(Geometry.PLANAR)
                .energy(1.0e6)  // Energy per unit area
                .ambientDensity(1.225)
                .numPoints(500)
                .build();

        System.out.println("Planar geometry (j=0):");
        System.out.printf("  Similarity exponent alpha = %.3f%n",
                params.getSimilarityExponent());
        System.out.println("  Shock radius scales as R(t) ~ t^(2/2) = t");

        TNSBlastWaveModel model = new TNSBlastWaveModel(params);

        // Get the similarity solution profiles
        SimilaritySolution sim = model.getSimilaritySolution();
        double[] xi = sim.getXi();
        double[] V = sim.getV();
        double[] G = sim.getG();
        double[] Z = sim.getZ();

        System.out.println("\nSimilarity solution profile (sample points):");
        System.out.printf("%-10s %-12s %-12s %-12s%n", "xi", "V", "G", "Z");
        System.out.println("-".repeat(48));

        // Print every 50th point
        for (int i = 0; i < xi.length; i += 50) {
            System.out.printf("%-10.4f %-12.4f %-12.4f %-12.6f%n",
                    xi[i], V[i], G[i], Z[i]);
        }
        // Always print the shock front
        int last = xi.length - 1;
        System.out.printf("%-10.4f %-12.4f %-12.4f %-12.6f%n",
                xi[last], V[last], G[last], Z[last]);

        // Dimensional solution at t = 1 ms
        BlastWaveSolution solution = model.solve(0.001);
        System.out.println("\nDimensional solution at t = 1 ms:");
        System.out.printf("  Shock position: %.4f m%n", solution.getShockRadius());
        System.out.printf("  Shock velocity: %.2f m/s%n", solution.getShockVelocity());
    }
}
