"""Write a standalone glTF 2.0 display surface and read back its mesh topology."""

import hashlib
import json
import struct

import numpy as np


def write_mesh(path, grid, xs, ys, bounds, step):
    nx, ny = len(xs), len(ys)
    x, y = np.meshgrid(xs, ys)
    pos = np.column_stack(
        (
            (x.ravel() - (grid.shape[1] - 1) / 2) * step,
            grid[y, x].ravel(),
            (y.ravel() - (grid.shape[0] - 1) / 2) * step,
        )
    ).astype("<f4")
    uv = np.column_stack(
        (x.ravel() / (grid.shape[1] - 1), y.ravel() / (grid.shape[0] - 1))
    ).astype("<f4")  # glTF uses top-left UV origin
    seq = np.arange(nx * ny, dtype="<u4").reshape(ny, nx)
    a, b, c, d = (
        seq[:-1, :-1].ravel(),
        seq[:-1, 1:].ravel(),
        seq[1:, :-1].ravel(),
        seq[1:, 1:].ravel(),
    )
    faces = np.stack((a, c, b, b, c, d), axis=1).reshape(-1, 3)
    normals = np.zeros(pos.shape, dtype="<f4")
    v = np.cross(
        pos[faces[:, 1]] - pos[faces[:, 0]], pos[faces[:, 2]] - pos[faces[:, 0]]
    )
    assert np.all(v[:, 1] > 0)
    for i in range(3):
        np.add.at(normals, faces[:, i], v)
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    arrays = [pos, normals, uv, faces.ravel()]
    views, accessors = [], []
    offset = 0
    for i, data in enumerate(arrays):
        views.append(
            {
                "buffer": 0,
                "byteOffset": offset,
                "byteLength": data.nbytes,
                "target": 34963 if i == 3 else 34962,
            }
        )
        acc = {
            "bufferView": i,
            "componentType": 5125 if i == 3 else 5126,
            "count": len(data),
            "type": ["VEC3", "VEC3", "VEC2", "SCALAR"][i],
        }
        if i == 0:
            acc.update(min=data.min(axis=0).tolist(), max=data.max(axis=0).tolist())
        accessors.append(acc)
        offset += data.nbytes
    licence_url = "https://dataspace.copernicus.eu/sites/default/files/media/files/2025-06/copernicus_contributing_mission_data_access_v2_cop_dem_licenses.pdf#page=19"
    copyright_notice = "produced using Copernicus WorldDEM™-90 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved"
    liability_notice = "The organisations in charge of the Copernicus programme by law or by delegation do not incur any liability for any use of the Copernicus WorldDEM™-90."
    geo = {
        "crs": "EPSG:32632",
        "origin_easting_m": (bounds[0] + bounds[2]) / 2,
        "origin_northing_m": (bounds[1] + bounds[3]) / 2,
        "horizontal_axes": "X east; Z south",
        "vertical_axis": "Y up, orthometric metres EGM2008",
        "source": "Copernicus GLO-90 DSM. Sampled from a 100 m lattice; display spacing varies from 100 to 500 m.",
        "source_doi": "https://doi.org/10.5270/ESA-c5d3d65",
        "licence": licence_url,
        "liability": liability_notice,
        "onward_distribution": "Subsequent users distributing this modified surface are bound by Article 6 of the linked GLO-90 licence.",
    }
    header = {
        "asset": {
            "version": "2.0",
            "generator": "Val Bormida terrain relief",
            "copyright": copyright_notice,
        },
        "scene": 0,
        "scenes": [{"nodes": [0]}],
        "nodes": [{"mesh": 0, "name": "Val Bormida terrain"}],
        "meshes": [
            {
                "extras": geo,
                "primitives": [
                    {
                        "attributes": {"POSITION": 0, "NORMAL": 1, "TEXCOORD_0": 2},
                        "indices": 3,
                        "mode": 4,
                    }
                ],
            }
        ],
        "buffers": [{"byteLength": offset}],
        "bufferViews": views,
        "accessors": accessors,
    }
    js = json.dumps(header, ensure_ascii=False, separators=(",", ":")).encode()
    js += b" " * (-len(js) % 4)
    length = 28 + len(js) + offset
    with path.open("wb") as f:
        f.write(struct.pack("<4sII", b"glTF", 2, length))
        f.write(struct.pack("<I4s", len(js), b"JSON"))
        f.write(js)
        f.write(struct.pack("<I4s", offset, b"BIN\0"))
        for data in arrays:
            f.write(data.tobytes())
    assert path.stat().st_size == length
    return nx, ny


def readback(path, grid, xs, ys, step):
    with path.open("rb") as f:
        magic, version, length = struct.unpack("<4sII", f.read(12))
        assert magic == b"glTF" and version == 2 and length == path.stat().st_size
        n, k = struct.unpack("<I4s", f.read(8))
        assert k == b"JSON"
        header = json.loads(f.read(n))
        n, k = struct.unpack("<I4s", f.read(8))
        assert k == b"BIN\0"
        buf = f.read(n)
        assert not f.read(1)

    def read(i, dtype, cols):
        v = header["bufferViews"][i]
        return np.frombuffer(
            buf, dtype=dtype, offset=v["byteOffset"], count=v["byteLength"] // 4
        ).reshape(-1, cols)

    pos = read(0, "<f4", 3)
    faces = read(3, "<u4", 3)
    nx, ny = len(xs), len(ys)
    assert pos.shape == (nx * ny, 3) and np.array_equal(
        pos[:, 1].reshape(ny, nx), grid[np.ix_(ys, xs)]
    )
    assert np.array_equal(
        pos[:, 0].reshape(ny, nx)[0], step * (xs - (grid.shape[1] - 1) / 2)
    )
    assert np.array_equal(
        pos[:, 2].reshape(ny, nx)[:, 0], step * (ys - (grid.shape[0] - 1) / 2)
    )
    assert np.max(np.abs(np.linalg.norm(read(1, "<f4", 3), axis=1) - 1)) < 1e-5
    assert faces.shape == (2 * (nx - 1) * (ny - 1), 3) and faces.max() < len(pos)
    # Encode undirected edges into integers so no heavyweight Python adjacency graph is needed.
    edges = np.concatenate(
        [
            np.minimum(faces[:, i], faces[:, (i + 1) % 3]).astype("int64") * len(pos)
            + np.maximum(faces[:, i], faces[:, (i + 1) % 3])
            for i in range(3)
        ]
    )
    keys, count = np.unique(edges, return_counts=True)
    assert count.max() == 2
    exterior = keys[count == 1]
    i, j = exterior // len(pos), exterior % len(pos)
    correct = ((i // nx == j // nx) & np.isin(i // nx, [0, ny - 1])) | (
        (i % nx == j % nx) & np.isin(i % nx, [0, nx - 1])
    )
    assert (
        correct.all()
        and len(exterior) == 2 * (nx + ny - 2)
        and len(pos) - len(keys) + len(faces) == 1
    )
    return {
        "vertices": len(pos),
        "triangles": len(faces),
        "boundary_edges": len(exterior),
        "boundary_edges_interior": int((~correct).sum()),
        "binary_vertex_and_index_bytes": n,
        "file_bytes": length,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    }
