use pivrust::{Error, Image, Mask, Roi};

#[test]
fn an_image_needs_as_many_values_as_pixels() {
    assert!(Image::new(4, 3, vec![0.0; 12]).is_ok());
    assert!(matches!(Image::new(4, 3, vec![0.0; 11]), Err(Error::Size(_))));
    assert!(matches!(Image::new(0, 3, vec![]), Err(Error::Size(_))));
}

#[test]
fn an_image_is_stored_row_by_row() {
    let image = Image::from_fn(3, 2, |x, y| (10 * y + x) as f32);
    assert_eq!(image.data(), [0.0, 1.0, 2.0, 10.0, 11.0, 12.0]);
    assert_eq!(image.get(2, 1), 12.0);
}

#[test]
fn integer_pixels_are_scaled_to_the_range_zero_to_one() {
    assert_eq!(Image::from_u8(2, 1, &[0, 255]).unwrap().data(), [0.0, 1.0]);
    assert_eq!(Image::from_u16(2, 1, &[0, 65535]).unwrap().data(), [0.0, 1.0]);
}

#[test]
fn cropping_keeps_the_pixels_of_the_region() {
    let image = Image::from_fn(5, 4, |x, y| (10 * y + x) as f32);
    let part = image.crop(Roi { x: 1, y: 2, width: 3, height: 2 }).unwrap();
    assert_eq!((part.width(), part.height()), (3, 2));
    assert_eq!(part.data(), [21.0, 22.0, 23.0, 31.0, 32.0, 33.0]);
    assert!(image.crop(Roi { x: 3, y: 0, width: 3, height: 1 }).is_err());
    assert!(image.crop(Roi { x: usize::MAX, y: 0, width: 2, height: 1 }).is_err());
}

#[test]
fn a_polygon_mask_excludes_pixels_whose_centre_is_inside() {
    let mask = Mask::from_polygons(6, 5, &[vec![(0.5, 0.5), (3.5, 0.5), (3.5, 2.5), (0.5, 2.5)]]);
    let excluded: Vec<(usize, usize)> =
        (0..5).flat_map(|y| (0..6).map(move |x| (x, y))).filter(|&(x, y)| mask.is_excluded(x, y)).collect();
    assert_eq!(excluded, [(1, 1), (2, 1), (3, 1), (1, 2), (2, 2), (3, 2)]);
}

#[test]
fn masks_combine_and_invert() {
    let left = Mask::from_fn(4, 1, |x, _| x < 1);
    let right = Mask::from_fn(4, 1, |x, _| x > 2);
    let both = left.union(&right).unwrap();
    assert_eq!(both.data(), [true, false, false, true]);
    assert_eq!(both.inverted().data(), [false, true, true, false]);
    assert!(left.union(&Mask::none(3, 1)).is_err());
}
