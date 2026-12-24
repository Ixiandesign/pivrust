//! Width and height of an interrogation window, or the distances between windows.

/// A width and a height in px.
///
/// Most windows are square, so a single number will do wherever a size is asked for: `32.into()` is 32 x 32 px and
/// `(64, 16).into()` is 64 px wide and 16 px high. Settings files likewise hold `32` or `[64, 16]`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Size {
    /// Extent along x.
    pub width: usize,
    /// Extent along y.
    pub height: usize,
}

impl Size {
    /// Number of pixels.
    pub fn area(self) -> usize {
        self.width * self.height
    }

    /// Whether both sides are equal.
    pub fn is_square(self) -> bool {
        self.width == self.height
    }

    /// A size with `f` applied to both sides.
    pub fn map(self, f: impl Fn(usize) -> usize) -> Self {
        Self { width: f(self.width), height: f(self.height) }
    }
}

impl From<usize> for Size {
    fn from(side: usize) -> Self {
        Self { width: side, height: side }
    }
}

impl From<(usize, usize)> for Size {
    fn from((width, height): (usize, usize)) -> Self {
        Self { width, height }
    }
}

/// `32`, or `64x16` if the sides differ.
impl std::fmt::Display for Size {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.is_square() {
            write!(f, "{}", self.width)
        } else {
            write!(f, "{}x{}", self.width, self.height)
        }
    }
}

#[cfg(feature = "serde")]
mod files {
    use super::Size;
    use serde::de::{Error, SeqAccess, Visitor};
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    impl Serialize for Size {
        fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
            if self.is_square() {
                self.width.serialize(serializer)
            } else {
                [self.width, self.height].serialize(serializer)
            }
        }
    }

    struct Either;

    impl<'de> Visitor<'de> for Either {
        type Value = Size;

        fn expecting(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            f.write_str("a number of pixels, or two of them as [width, height]")
        }

        fn visit_u64<E: Error>(self, side: u64) -> Result<Size, E> {
            usize::try_from(side).map(Size::from).map_err(E::custom)
        }

        fn visit_i64<E: Error>(self, side: i64) -> Result<Size, E> {
            usize::try_from(side).map(Size::from).map_err(|_| E::custom("a size cannot be negative"))
        }

        fn visit_seq<A: SeqAccess<'de>>(self, mut sides: A) -> Result<Size, A::Error> {
            let mut next = |k: usize| sides.next_element()?.ok_or_else(|| A::Error::invalid_length(k, &self));
            let size = Size { width: next(0)?, height: next(1)? };
            if sides.next_element::<usize>()?.is_some() {
                return Err(A::Error::invalid_length(3, &self));
            }
            Ok(size)
        }
    }

    impl<'de> Deserialize<'de> for Size {
        fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
            deserializer.deserialize_any(Either)
        }
    }
}
