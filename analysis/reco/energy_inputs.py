"""Photon scan energies and single-cluster window selection."""

ENERGIES = [1, 2, 5, 10, 50, 100, 200, 300]


def single_cluster(plane, cells):
    # The local window is clipped, never wrapped, at detector edges.
    seed = plane.argmax(axis=1)
    ix, iy = cells['ix'], cells['iy']
    mask = ((abs(ix[None, :] - ix[seed, None]) <= 1)
            & (abs(iy[None, :] - iy[seed, None]) <= 1))
    return seed, plane * mask
