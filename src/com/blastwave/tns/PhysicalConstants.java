package com.blastwave.tns;

/**
 * Physical constants and common parameter values for blast wave calculations.
 */
public final class PhysicalConstants {

    private PhysicalConstants() {
        // Utility class, no instantiation
    }

    // Universal constants
    public static final double BOLTZMANN = 1.380649e-23;      // Boltzmann constant [J/K]
    public static final double AVOGADRO = 6.02214076e23;      // Avogadro's number [1/mol]
    public static final double R_UNIVERSAL = 8.314462;        // Universal gas constant [J/(mol·K)]

    // Specific gas constants [J/(kg·K)]
    public static final double R_AIR = 287.058;               // Dry air
    public static final double R_NITROGEN = 296.8;            // N2
    public static final double R_OXYGEN = 259.8;              // O2
    public static final double R_HYDROGEN = 4124.2;           // H2
    public static final double R_HELIUM = 2077.1;             // He
    public static final double R_ARGON = 208.1;               // Ar
    public static final double R_CO2 = 188.9;                 // CO2

    // Ratio of specific heats (gamma) for ideal gases
    public static final double GAMMA_MONATOMIC = 5.0 / 3.0;   // He, Ar, etc.
    public static final double GAMMA_DIATOMIC = 7.0 / 5.0;    // N2, O2, air
    public static final double GAMMA_AIR = 1.4;
    public static final double GAMMA_POLYATOMIC = 4.0 / 3.0;  // CO2, H2O vapor

    // Standard atmosphere conditions
    public static final double ATM_PRESSURE = 101325.0;       // Standard pressure [Pa]
    public static final double ATM_TEMPERATURE = 288.15;      // Standard temperature [K]
    public static final double ATM_DENSITY = 1.225;           // Air density at STP [kg/m³]

    // Energy conversion factors
    public static final double JOULES_PER_KILOTON_TNT = 4.184e12;   // 1 kt TNT = 4.184 TJ
    public static final double JOULES_PER_MEGATON_TNT = 4.184e15;   // 1 Mt TNT = 4.184 PJ
    public static final double JOULES_PER_TON_TNT = 4.184e9;        // 1 ton TNT = 4.184 GJ
    public static final double JOULES_PER_POUND_TNT = 1.93e6;       // 1 lb TNT ≈ 1.93 MJ
    public static final double JOULES_PER_KILOGRAM_TNT = 4.184e6;   // 1 kg TNT = 4.184 MJ

    /**
     * Converts energy from kilotons of TNT equivalent to Joules.
     */
    public static double kilotonsTNTtoJoules(double kilotons) {
        return kilotons * JOULES_PER_KILOTON_TNT;
    }

    /**
     * Converts energy from Joules to kilotons of TNT equivalent.
     */
    public static double joulesToKilotonsTNT(double joules) {
        return joules / JOULES_PER_KILOTON_TNT;
    }

    /**
     * Computes the sound speed in an ideal gas.
     * c = sqrt(gamma * R * T)
     */
    public static double soundSpeed(double gamma, double specificGasConstant, double temperature) {
        return Math.sqrt(gamma * specificGasConstant * temperature);
    }

    /**
     * Computes the sound speed in air at a given temperature.
     */
    public static double soundSpeedInAir(double temperature) {
        return soundSpeed(GAMMA_AIR, R_AIR, temperature);
    }
}
