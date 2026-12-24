//! Binary formats, written straight from their published descriptions.

use super::Table;
use crate::VectorField;

/// VTK legacy format, version 3.0, big-endian. Rows are written with rising `y`, as VTK needs.
pub(super) fn vtk(field: &VectorField, table: &Table) -> Vec<u8> {
    let (columns, rows) = (field.columns(), field.rows());
    let up = field.spacing().1 >= 0.0;
    let order: Vec<usize> = (0..rows).map(|r| if up { r } else { rows - 1 - r }).collect();
    // the second line may hold 255 characters and no line break
    let codes = format!("status 0 valid, 1 second peak, 2 replaced, 3 rejected, 4 masked; reason {}", super::reasons());
    let start = format!("# vtk DataFile Version 3.0\npivrust; {codes}\nBINARY\nDATASET RECTILINEAR_GRID\n");
    let mut out = start.into_bytes();
    out.extend(format!("DIMENSIONS {columns} {rows} 1\n").bytes());
    let doubles = |out: &mut Vec<u8>, values: &mut dyn Iterator<Item = f64>| {
        values.for_each(|v| out.extend(v.to_be_bytes()));
        out.push(b'\n');
    };
    out.extend(format!("X_COORDINATES {columns} double\n").bytes());
    doubles(&mut out, &mut field.x.iter().copied());
    out.extend(format!("Y_COORDINATES {rows} double\n").bytes());
    doubles(&mut out, &mut order.iter().map(|&r| field.y[r]));
    out.extend(b"Z_COORDINATES 1 double\n");
    doubles(&mut out, &mut std::iter::once(0.0));
    out.extend(format!("POINT_DATA {}\nVECTORS velocity double\n", field.len()).bytes());
    let points = || order.iter().flat_map(|&r| (0..columns).map(move |c| r * columns + c));
    doubles(&mut out, &mut points().flat_map(|k| [field.u[k], field.v[k], 0.0]));
    for (name, _, values) in &table.columns {
        out.extend(format!("SCALARS {} double 1\nLOOKUP_TABLE default\n", name.replace(' ', "_")).bytes());
        doubles(&mut out, &mut points().map(|k| values[k]));
    }
    out
}

/// MATLAB level 5 MAT-file, uncompressed.
pub(super) fn matlab(field: &VectorField, table: &Table) -> Vec<u8> {
    let mut out = format!("{:<124}", "MATLAB 5.0 MAT-file, written by pivrust").into_bytes();
    out.extend([0x00, 0x01, b'I', b'M']);
    let element = |kind: u32, data: &[u8]| -> Vec<u8> {
        let mut e = kind.to_le_bytes().to_vec();
        e.extend((data.len() as u32).to_le_bytes());
        e.extend(data);
        e.resize(e.len().next_multiple_of(8), 0);
        e
    };
    let mut matrix = |name: &str, rows: usize, columns: usize, class: u8, kind: u32, data: Vec<u8>| {
        let mut body = element(6, &[class, 0, 0, 0, 0, 0, 0, 0]);
        body.extend(element(5, &[(rows as u32).to_le_bytes(), (columns as u32).to_le_bytes()].concat()));
        body.extend(element(1, name.as_bytes()));
        body.extend(element(kind, &data));
        out.extend(element(14, &body));
    };
    let bytes = |values: &mut dyn Iterator<Item = f64>| values.flat_map(f64::to_le_bytes).collect::<Vec<u8>>();
    matrix("x", 1, field.columns(), 6, 9, bytes(&mut field.x.iter().copied()));
    matrix("y", 1, field.rows(), 6, 9, bytes(&mut field.y.iter().copied()));
    for (name, _, values) in &table.columns {
        // MATLAB stores columns first
        let turned = (0..field.columns()).flat_map(|c| (0..field.rows()).map(move |r| r * field.columns() + c));
        matrix(name, field.rows(), field.columns(), 6, 9, bytes(&mut turned.map(|k| values[k])));
    }
    for (name, unit) in [("length_unit", &field.units.length), ("velocity_unit", &field.units.velocity)] {
        let letters: Vec<u16> = unit.encode_utf16().collect();
        matrix(name, 1, letters.len(), 4, 17, letters.iter().flat_map(|c| c.to_le_bytes()).collect());
    }
    out
}

/// NumPy arrays in an uncompressed zip archive.
pub(super) fn numpy(field: &VectorField, table: &Table) -> Vec<u8> {
    let array = |shape: String, values: &[f64]| -> Vec<u8> {
        let mut head = format!("{{'descr': '<f8', 'fortran_order': False, 'shape': {shape}, }}");
        while (10 + head.len() + 1) % 64 != 0 {
            head.push(' ');
        }
        head.push('\n');
        let mut out = b"\x93NUMPY\x01\x00".to_vec();
        out.extend((head.len() as u16).to_le_bytes());
        out.extend(head.bytes());
        values.iter().for_each(|v| out.extend(v.to_le_bytes()));
        out
    };
    let mut files = vec![
        ("x", array(format!("({},)", field.columns()), &field.x)),
        ("y", array(format!("({},)", field.rows()), &field.y)),
    ];
    files.extend(
        table
            .columns
            .iter()
            .map(|(name, _, values)| (*name, array(format!("({}, {})", field.rows(), field.columns()), values))),
    );
    zip(&files)
}

fn zip(files: &[(&str, Vec<u8>)]) -> Vec<u8> {
    let (mut out, mut index) = (Vec::new(), Vec::new());
    for (name, data) in files {
        let name = format!("{name}.npy");
        // version, flags, no compression, time, date (1 January 1980)
        let mut shared: Vec<u8> = [20u16, 0, 0, 0, 0x21].iter().flat_map(|v| v.to_le_bytes()).collect();
        for value in [crc32(data), data.len() as u32, data.len() as u32] {
            shared.extend(value.to_le_bytes());
        }
        shared.extend((name.len() as u16).to_le_bytes());
        shared.extend([0, 0]);
        let start = out.len() as u32;
        out.extend(b"PK\x03\x04");
        out.extend(&shared);
        out.extend(name.bytes());
        out.extend(data);
        index.extend(b"PK\x01\x02\x14\x00");
        index.extend(&shared);
        index.extend([0; 10]);
        index.extend(start.to_le_bytes());
        index.extend(name.bytes());
    }
    let (start, count) = (out.len() as u32, files.len() as u16);
    out.extend(&index);
    out.extend(b"PK\x05\x06\0\0\0\0");
    out.extend([count.to_le_bytes(), count.to_le_bytes()].concat());
    out.extend((index.len() as u32).to_le_bytes());
    out.extend(start.to_le_bytes());
    out.extend([0, 0]);
    out
}

fn crc32(data: &[u8]) -> u32 {
    let table: [u32; 256] =
        std::array::from_fn(|k| (0..8).fold(k as u32, |c, _| if c & 1 == 1 { 0xEDB8_8320 ^ (c >> 1) } else { c >> 1 }));
    !data.iter().fold(!0, |c, byte| table[((c ^ u32::from(*byte)) & 0xFF) as usize] ^ (c >> 8))
}

/// NetCDF classic format.
pub(super) fn netcdf(field: &VectorField, table: &Table) -> Vec<u8> {
    let number = |out: &mut Vec<u8>, value: usize| out.extend((value as u32).to_be_bytes());
    let text = |out: &mut Vec<u8>, value: &str| {
        out.extend((value.len() as u32).to_be_bytes());
        out.extend(value.bytes());
        out.resize(out.len().next_multiple_of(4), 0);
    };
    let attributes = |out: &mut Vec<u8>, list: &[(&str, &str)]| {
        number(out, if list.is_empty() { 0 } else { 12 });
        number(out, list.len());
        for (name, value) in list {
            text(out, name);
            number(out, 2);
            text(out, value);
        }
    };
    let mut head = b"CDF\x01".to_vec();
    number(&mut head, 0);
    number(&mut head, 10);
    number(&mut head, 2);
    for (name, length) in [("y", field.rows()), ("x", field.columns())] {
        text(&mut head, name);
        number(&mut head, length);
    }
    attributes(
        &mut head,
        &[
            ("title", "PIV vector field"),
            ("source", "pivrust"),
            ("status_codes", "0 valid, 1 second peak, 2 replaced, 3 rejected, 4 masked"),
            ("reason_codes", &super::reasons()),
        ],
    );
    let mut variables: Vec<(&str, &str, Vec<usize>, &[f64])> =
        vec![("x", &field.units.length, vec![1], &field.x), ("y", &field.units.length, vec![0], &field.y)];
    variables.extend(table.columns.iter().map(|(name, unit, values)| (*name, *unit, vec![0, 1], values.as_slice())));
    number(&mut head, 11);
    number(&mut head, variables.len());
    let mut places = Vec::new();
    for (name, unit, dimensions, values) in &variables {
        text(&mut head, name);
        number(&mut head, dimensions.len());
        dimensions.iter().for_each(|d| number(&mut head, *d));
        let units = [("units", *unit)];
        attributes(&mut head, if unit.is_empty() { &[] } else { &units });
        number(&mut head, 6);
        number(&mut head, 8 * values.len());
        places.push(head.len());
        number(&mut head, 0);
    }
    let mut start = head.len();
    for (place, (_, _, _, values)) in places.into_iter().zip(&variables) {
        head[place..place + 4].copy_from_slice(&(start as u32).to_be_bytes());
        start += 8 * values.len();
    }
    for (_, _, _, values) in &variables {
        values.iter().for_each(|v| head.extend(v.to_be_bytes()));
    }
    head
}

#[cfg(test)]
mod tests {
    #[test]
    fn the_checksum_matches_its_published_check_value() {
        assert_eq!(super::crc32(b"123456789"), 0xCBF4_3926);
    }
}
