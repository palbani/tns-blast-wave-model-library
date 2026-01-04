package com.blastwave.tns;

/**
 * Enumeration representing the geometry of the blast wave problem.
 * The geometry affects the similarity exponent and the governing equations.
 */
public enum Geometry {
    /**
     * Planar (1D) geometry - blast wave in a slab.
     * Symmetry index j = 0
     */
    PLANAR(0),

    /**
     * Cylindrical (2D) geometry - blast wave from a line source.
     * Symmetry index j = 1
     */
    CYLINDRICAL(1),

    /**
     * Spherical (3D) geometry - blast wave from a point source.
     * Symmetry index j = 2
     */
    SPHERICAL(2);

    private final int symmetryIndex;

    Geometry(int symmetryIndex) {
        this.symmetryIndex = symmetryIndex;
    }

    /**
     * Returns the symmetry index (j) used in the governing equations.
     * j = 0 for planar, 1 for cylindrical, 2 for spherical.
     */
    public int getSymmetryIndex() {
        return symmetryIndex;
    }

    /**
     * Returns the spatial dimension corresponding to this geometry.
     */
    public int getDimension() {
        return symmetryIndex + 1;
    }

    /**
     * Returns the similarity exponent alpha = 2/(j+2) for the shock radius.
     * R(t) ∝ t^alpha
     */
    public double getSimilarityExponent() {
        return 2.0 / (symmetryIndex + 2.0);
    }
}
