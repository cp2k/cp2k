!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Stream a QVF v1 manifest and its members to an uncompressed ZIP64 archive.
! **************************************************************************************************
MODULE qvf_archive
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE machine,                         ONLY: m_mov
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: qvf_archive_type, qvf_open, qvf_section, qvf_begin, qvf_put, qvf_end, qvf_close, &
             qvf_int, qvf_tensor, qvf_numbers

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qvf_archive'
   INTEGER(int_8), PARAMETER :: mask32 = INT(Z'FFFFFFFF', int_8)

   ! SHA-256 round constants from FIPS 180-4, section 4.2.2.
   INTEGER(int_8), PARAMETER :: sha256_k(64) = [ &
                               INT(Z'428A2F98', int_8), INT(Z'71374491', int_8), INT(Z'B5C0FBCF', int_8), INT(Z'E9B5DBA5', int_8), &
                               INT(Z'3956C25B', int_8), INT(Z'59F111F1', int_8), INT(Z'923F82A4', int_8), INT(Z'AB1C5ED5', int_8), &
                               INT(Z'D807AA98', int_8), INT(Z'12835B01', int_8), INT(Z'243185BE', int_8), INT(Z'550C7DC3', int_8), &
                               INT(Z'72BE5D74', int_8), INT(Z'80DEB1FE', int_8), INT(Z'9BDC06A7', int_8), INT(Z'C19BF174', int_8), &
                               INT(Z'E49B69C1', int_8), INT(Z'EFBE4786', int_8), INT(Z'0FC19DC6', int_8), INT(Z'240CA1CC', int_8), &
                               INT(Z'2DE92C6F', int_8), INT(Z'4A7484AA', int_8), INT(Z'5CB0A9DC', int_8), INT(Z'76F988DA', int_8), &
                               INT(Z'983E5152', int_8), INT(Z'A831C66D', int_8), INT(Z'B00327C8', int_8), INT(Z'BF597FC7', int_8), &
                               INT(Z'C6E00BF3', int_8), INT(Z'D5A79147', int_8), INT(Z'06CA6351', int_8), INT(Z'14292967', int_8), &
                               INT(Z'27B70A85', int_8), INT(Z'2E1B2138', int_8), INT(Z'4D2C6DFC', int_8), INT(Z'53380D13', int_8), &
                               INT(Z'650A7354', int_8), INT(Z'766A0ABB', int_8), INT(Z'81C2C92E', int_8), INT(Z'92722C85', int_8), &
                               INT(Z'A2BFE8A1', int_8), INT(Z'A81A664B', int_8), INT(Z'C24B8B70', int_8), INT(Z'C76C51A3', int_8), &
                               INT(Z'D192E819', int_8), INT(Z'D6990624', int_8), INT(Z'F40E3585', int_8), INT(Z'106AA070', int_8), &
                               INT(Z'19A4C116', int_8), INT(Z'1E376C08', int_8), INT(Z'2748774C', int_8), INT(Z'34B0BCB5', int_8), &
                               INT(Z'391C0CB3', int_8), INT(Z'4ED8AA4A', int_8), INT(Z'5B9CCA4F', int_8), INT(Z'682E6FF3', int_8), &
                               INT(Z'748F82EE', int_8), INT(Z'78A5636F', int_8), INT(Z'84C87814', int_8), INT(Z'8CC70208', int_8), &
                                INT(Z'90BEFFFA', int_8), INT(Z'A4506CEB', int_8), INT(Z'BEF9A3F7', int_8), INT(Z'C67178F2', int_8)]

   TYPE qvf_archive_type
      PRIVATE
      INTEGER :: unit = -1, used = 0, entries = 0
      INTEGER(int_8) :: offset = 0, length = 0, crc = 0, table(0:255) = 0, hash(8) = 0
      CHARACTER(LEN=:), ALLOCATABLE :: path, directory, manifest, section, name
      CHARACTER(LEN=32768) :: buffer = ""
   END TYPE qvf_archive_type

CONTAINS

! **************************************************************************************************
!> \brief Encode an unsigned ZIP field independently of the host byte order.
!> \param n Value to encode
!> \param width Number of octets
!> \return Little-endian representation
! **************************************************************************************************
   PURE FUNCTION little(n, width) RESULT(bytes)
      INTEGER(int_8), INTENT(IN)                         :: n
      INTEGER, INTENT(IN)                                :: width
      CHARACTER(LEN=width)                               :: bytes

      INTEGER                                            :: i

      DO i = 1, width
         bytes(i:i) = CHAR(INT(IBITS(n, 8*(i - 1), 8)))
      END DO
   END FUNCTION little

! **************************************************************************************************
!> \brief Format a JSON integer without rounding.
!> \param n Value
!> \return Decimal digits
! **************************************************************************************************
   FUNCTION qvf_int(n) RESULT(text)
      INTEGER, INTENT(IN)                                :: n
      CHARACTER(LEN=:), ALLOCATABLE                      :: text

      CHARACTER(LEN=24)                                  :: tmp

      WRITE (tmp, '(I0)') n
      text = TRIM(tmp)
   END FUNCTION qvf_int

! **************************************************************************************************
!> \brief Start a temporary archive next to the destination and prepare the ZIP CRC table.
!> \param z Output archive
!> \param path Final file name
!> \param version CP2K version string
!> \param density Include the scalar density extension
!> \param soc Include the Pauli spinor extension
! **************************************************************************************************
   SUBROUTINE qvf_open(z, path, version, density, soc)
      TYPE(qvf_archive_type), INTENT(OUT)                :: z
      CHARACTER(LEN=*), INTENT(IN)                       :: path, version
      LOGICAL, INTENT(IN)                                :: density, soc

      CHARACTER(LEN=*), PARAMETER :: extension = '{"version":"1.0","critical":false}'

      INTEGER                                            :: i, j
      INTEGER(int_8)                                     :: r

      IF (STORAGE_SIZE(0.0_dp) /= 64 .OR. STORAGE_SIZE('a') /= 8) THEN
         CPABORT("QVF requires 64-bit reals and octets")
      END IF
      z%path = TRIM(path)
      CALL open_file(file_name=z%path//".part", unit_number=z%unit, file_status="NEW", &
                     file_access="STREAM", file_form="UNFORMATTED", file_action="WRITE")
      z%directory = ""
      DO i = 0, 255
         r = i
         DO j = 1, 8
            r = IEOR(SHIFTR(r, 1), MERGE(INT(Z'EDB88320', int_8), 0_int_8, BTEST(r, 0)))
         END DO
         z%table(i) = r
      END DO
      z%manifest = '{"qvf_version":1,"byte_order":"little","source":{"program":"CP2K","version":"'// &
                   TRIM(version)//'","calculation":"Quickstep"}'
      IF (density .OR. soc) THEN
         z%manifest = z%manifest//',"extensions":{'
         IF (density) z%manifest = z%manifest//'"x_vibyverse":'//extension
         IF (density .AND. soc) z%manifest = z%manifest//','
         IF (soc) z%manifest = z%manifest//'"x_cp2k":'//extension
         z%manifest = z%manifest//'}'
      END IF
      z%manifest = z%manifest//',"sections":['
   END SUBROUTINE qvf_open

! **************************************************************************************************
!> \brief Start a section, linking child data to the scalar reference.
!> \param z Archive
!> \param id Section identifier
!> \param kind QVF section kind
! **************************************************************************************************
   SUBROUTINE qvf_section(z, id, kind)
      TYPE(qvf_archive_type), INTENT(INOUT)              :: z
      CHARACTER(LEN=*), INTENT(IN)                       :: id, kind

      IF (ALLOCATED(z%section)) z%manifest = z%manifest//'}},'
      z%section = id
      z%manifest = z%manifest//'{"id":"'//id//'","kind":"'//kind//'",'
      IF (id == 'wf') z%manifest = z%manifest//'"structure_ref":"structure",'
      IF (id /= 'wf' .AND. id /= 'structure') z%manifest = z%manifest//'"x_parent":"wf",'
      z%manifest = z%manifest//'"members":{'
   END SUBROUTINE qvf_section

! **************************************************************************************************
!> \brief Start a member. The local ZIP header is filled after the final byte count is known.
!> \param z Archive
!> \param role Member role, omitted for the manifest
!> \param dims Shape in C order for binary data
! **************************************************************************************************
   SUBROUTINE qvf_begin(z, role, dims)
      TYPE(qvf_archive_type), INTENT(INOUT)              :: z
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: role
      INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL        :: dims

      INTEGER                                            :: i

      z%length = 0
      z%used = 0
      z%crc = mask32
      z%hash = [INT(Z'6A09E667', int_8), INT(Z'BB67AE85', int_8), INT(Z'3C6EF372', int_8), INT(Z'A54FF53A', int_8), &
                INT(Z'510E527F', int_8), INT(Z'9B05688C', int_8), INT(Z'1F83D9AB', int_8), INT(Z'5BE0CD19', int_8)]
      IF (.NOT. PRESENT(role)) THEN
         z%name = "manifest.json"
         RETURN
      END IF
      z%name = z%section//"/"//role//MERGE(".bin ", ".json", PRESENT(dims))
      z%name = TRIM(z%name)
      i = LEN(z%manifest)
      IF (z%manifest(i:i) /= '{') z%manifest = z%manifest//','
      z%manifest = z%manifest//'"'//role//'":{"path":"'//z%name//'","format":'
      IF (PRESENT(dims)) THEN
         z%manifest = z%manifest//'"binary","dtype":"float64","shape":['
         DO i = 1, SIZE(dims)
            IF (i > 1) z%manifest = z%manifest//','
            z%manifest = z%manifest//qvf_int(dims(i))
         END DO
         z%manifest = z%manifest//']'
      ELSE
         z%manifest = z%manifest//'"json"'
      END IF
   END SUBROUTINE qvf_begin

! **************************************************************************************************
!> \brief Buffer octets in complete SHA-256 blocks, independent of matrix dimensions.
!> \param z Archive
!> \param bytes Payload fragment
! **************************************************************************************************
   SUBROUTINE qvf_put(z, bytes)
      TYPE(qvf_archive_type), INTENT(INOUT)              :: z
      CHARACTER(LEN=*), INTENT(IN)                       :: bytes

      INTEGER                                            :: i, n

      i = 1
      DO WHILE (i <= LEN(bytes))
         n = MIN(LEN(z%buffer) - z%used, LEN(bytes) - i + 1)
         z%buffer(z%used + 1:z%used + n) = bytes(i:i + n - 1)
         i = i + n
         z%used = z%used + n
         IF (z%used == LEN(z%buffer)) CALL flush_member(z, .FALSE.)
      END DO
   END SUBROUTINE qvf_put

! **************************************************************************************************
!> \brief Emit numerical JSON with round-trip precision and no locale-dependent separators.
!> \param z Archive
!> \param values Vector in storage order
! **************************************************************************************************
   SUBROUTINE qvf_numbers(z, values)
      TYPE(qvf_archive_type), INTENT(INOUT)              :: z
      REAL(dp), DIMENSION(:), INTENT(IN)                 :: values

      CHARACTER(LEN=26)                                  :: item
      INTEGER                                            :: i

      CALL qvf_put(z, '[')
      DO i = 1, SIZE(values)
         IF (.NOT. ieee_is_finite(values(i))) CALL write_failed(z)
         IF (i > 1) CALL qvf_put(z, ',')
         WRITE (item, '(ES26.16E3)', DECIMAL='POINT') values(i)
         CALL qvf_put(z, TRIM(ADJUSTL(item)))
      END DO
      CALL qvf_put(z, ']')
   END SUBROUTINE qvf_numbers

! **************************************************************************************************
!> \brief Write contiguous column-major arrays as little-endian float64 in reversed dimension order.
!>        Complex numbers use interleaved real and imaginary parts except for real GTO coefficients.
!> \param z Archive
!> \param role Member role
!> \param dims Shape in the manifest, including the component axis for complex numbers
!> \param values Real array
!> \param amplitudes Complex array
!> \param real_only Keep just the real part for Gamma orbitals
! **************************************************************************************************
   SUBROUTINE qvf_tensor(z, role, dims, values, amplitudes, real_only)
      TYPE(qvf_archive_type), INTENT(INOUT)              :: z
      CHARACTER(LEN=*), INTENT(IN)                       :: role
      INTEGER, DIMENSION(:), INTENT(IN)                  :: dims
      REAL(dp), DIMENSION(*), INTENT(IN), OPTIONAL       :: values
      COMPLEX(dp), DIMENSION(*), INTENT(IN), OPTIONAL    :: amplitudes
      LOGICAL, INTENT(IN), OPTIONAL                      :: real_only

      INTEGER                                            :: i, n, stride
      INTEGER(int_8)                                     :: count, first, last
      REAL(dp)                                           :: block(2048)
      CHARACTER(LEN=8*SIZE(block))                       :: bytes

      CPASSERT(PRESENT(values) .NEQV. PRESENT(amplitudes))
      stride = MERGE(2, 1, PRESENT(amplitudes))
      IF (PRESENT(real_only)) THEN
         IF (real_only) stride = 1
      END IF
      CALL qvf_begin(z, role, dims)
      count = PRODUCT(INT(dims, int_8))/stride
      DO first = 1, count, SIZE(block)/stride
         last = MIN(count, first + SIZE(block)/stride - 1)
         n = INT(last - first + 1)*stride
         IF (PRESENT(values)) THEN
            block(:n) = values(first:last)
         ELSE IF (stride == 1) THEN
            block(:n) = REAL(amplitudes(first:last), dp)
         ELSE
            block(:n:2) = REAL(amplitudes(first:last), dp)
            block(2:n:2) = AIMAG(amplitudes(first:last))
         END IF
         IF (.NOT. ALL(ieee_is_finite(block(:n)))) CALL write_failed(z)
         IF (TRANSFER(1_int_8, 'a') == CHAR(1)) THEN
            bytes(:8*n) = TRANSFER(block(:n), bytes(:8*n))
         ELSE
            DO i = 1, n
               bytes(8*i - 7:8*i) = little(TRANSFER(block(i), 0_int_8), 8)
            END DO
         END IF
         CALL qvf_put(z, bytes(:8*n))
      END DO
      CALL qvf_end(z)
   END SUBROUTINE qvf_tensor

! **************************************************************************************************
!> \brief Flush data, including the final partial digest block when needed.
!> \param z Archive
!> \param last Last block of this member
! **************************************************************************************************
   SUBROUTINE flush_member(z, last)
      TYPE(qvf_archive_type), INTENT(INOUT)              :: z
      LOGICAL, INTENT(IN)                                :: last

      CHARACTER(LEN=128)                                 :: tail
      INTEGER                                            :: i, n, stat
      INTEGER(int_8)                                     :: pos, slot

      ! ZIP offsets are zero-based. Skip the fixed 30 bytes, file name and 20-byte ZIP64 extra field.
      pos = z%offset + 51 + LEN(z%name) + z%length
      IF (z%used > 0) THEN
         WRITE (z%unit, POS=pos, IOSTAT=stat) z%buffer(:z%used)
         IF (stat /= 0) CALL write_failed(z)
      END IF
      z%length = z%length + z%used
      DO i = 1, z%used
         slot = IEOR(IAND(z%crc, 255_int_8), INT(ICHAR(z%buffer(i:i)), int_8))
         z%crc = IEOR(SHIFTR(z%crc, 8), z%table(slot))
      END DO
      DO i = 1, z%used - 63, 64
         CALL sha256_block(z%hash, z%buffer(i:i + 63))
      END DO
      IF (last) THEN
         n = MERGE(64, 128, z%used - i + 1 < 56)
         tail = REPEAT(CHAR(0), LEN(tail))
         tail(:z%used - i + 2) = z%buffer(i:z%used)//CHAR(128)
         DO i = 1, 8
            tail(n - i + 1:n - i + 1) = CHAR(INT(IBITS(SHIFTL(z%length, 3), 8*(i - 1), 8)))
         END DO
         CALL sha256_block(z%hash, tail(:64))
         IF (n == 128) CALL sha256_block(z%hash, tail(65:))
      END IF
      z%used = 0
   END SUBROUTINE flush_member

! **************************************************************************************************
!> \brief Record the CRC, byte lengths and offset in the ZIP headers and the digest in the manifest.
!> \param z Archive
! **************************************************************************************************
   SUBROUTINE qvf_end(z)
      TYPE(qvf_archive_type), INTENT(INOUT)              :: z

      CHARACTER(LEN=24)                                  :: length
      CHARACTER(LEN=64)                                  :: digest
      CHARACTER(LEN=:), ALLOCATABLE                      :: fields, sizes
      INTEGER                                            :: i, stat

      CALL flush_member(z, .TRUE.)
      ! Version 4.5, no flags, STORE, DOS epoch, CRC-32, sentinel sizes and file name length.
      fields = little(45_int_8, 2)//little(0_int_8, 6)//little(33_int_8, 2)// &
               little(IEOR(z%crc, mask32), 4)//little(-1_int_8, 8)//little(LEN(z%name, KIND=int_8), 2)
      sizes = REPEAT(little(z%length, 8), 2)
      WRITE (z%unit, POS=z%offset + 1, IOSTAT=stat) "PK"//CHAR(3)//CHAR(4)//fields//little(20_int_8, 2)// &
         z%name//little(1_int_8, 2)//little(16_int_8, 2)//sizes
      IF (stat /= 0) CALL write_failed(z)
      z%directory = z%directory//"PK"//CHAR(1)//CHAR(2)//little(45_int_8, 2)//fields//little(28_int_8, 2)// &
                    little(0_int_8, 6)//little(0_int_8, 4)//little(mask32, 4)//z%name// &
                    little(1_int_8, 2)//little(24_int_8, 2)//sizes//little(z%offset, 8)
      z%offset = z%offset + 50 + LEN(z%name) + z%length
      z%entries = z%entries + 1
      IF (z%name == "manifest.json") RETURN
      WRITE (digest, '(8Z8.8)') z%hash
      DO i = 1, LEN(digest)
         IF (digest(i:i) >= 'A' .AND. digest(i:i) <= 'F') digest(i:i) = CHAR(ICHAR(digest(i:i)) + 32)
      END DO
      WRITE (length, '(I0)') z%length
      z%manifest = z%manifest//',"sha256":"'//digest//'","size":'//TRIM(length)//'}'
   END SUBROUTINE qvf_end

! **************************************************************************************************
!> \brief Write the manifest last, followed by the ZIP64 directory, locator and legacy end record.
!> \param z Archive
! **************************************************************************************************
   SUBROUTINE qvf_close(z)
      TYPE(qvf_archive_type), INTENT(INOUT)              :: z

      INTEGER                                            :: stat
      INTEGER(int_8)                                     :: length, n

      CALL qvf_begin(z)
      CALL qvf_put(z, z%manifest//'}}]}')
      CALL qvf_end(z)
      n = z%entries
      length = LEN(z%directory, KIND=int_8)
      WRITE (z%unit, POS=z%offset + 1, IOSTAT=stat) z%directory, &
         "PK"//CHAR(6)//CHAR(6)//little(44_int_8, 8)//REPEAT(little(45_int_8, 2), 2)//little(0_int_8, 8)// &
         REPEAT(little(n, 8), 2)//little(length, 8)//little(z%offset, 8), &
         "PK"//CHAR(6)//CHAR(7)//little(0_int_8, 4)//little(z%offset + length, 8)//little(1_int_8, 4), &
         "PK"//CHAR(5)//CHAR(6)//little(0_int_8, 4)//REPEAT(little(n, 2), 2)//little(-1_int_8, 8)//little(0_int_8, 2)
      IF (stat /= 0) CALL write_failed(z)
      CALL close_file(z%unit)
      CALL m_mov(z%path//".part", z%path)
   END SUBROUTINE qvf_close

! **************************************************************************************************
!> \brief Preserve any previous archive on write failure.
!> \param z Archive
! **************************************************************************************************
   SUBROUTINE write_failed(z)
      TYPE(qvf_archive_type), INTENT(INOUT)              :: z

      CALL close_file(z%unit, file_status="DELETE")
      CPABORT("Error writing QVF file "//z%path)
   END SUBROUTINE write_failed

! **************************************************************************************************
!> \brief SHA-256 compression for the mandatory QVF member checksum (FIPS 180-4, section 6.2).
!>        Use wider accumulators to avoid signed integer overflow in the modulo 2^32 sums.
!> \param hash Running digest
!> \param block One 512-bit message block
! **************************************************************************************************
   PURE SUBROUTINE sha256_block(hash, block)
      INTEGER(int_8), DIMENSION(8), INTENT(INOUT)        :: hash
      CHARACTER(LEN=64), INTENT(IN)                      :: block

      INTEGER                                            :: i, j
      INTEGER(int_8)                                     :: a, b, c, d, e, f, g, h, t1, t2, w(64), &
                                                            x, y

      DO i = 1, 16
         w(i) = 0
         DO j = 4*i - 3, 4*i
            w(i) = 256*w(i) + ICHAR(block(j:j))
         END DO
      END DO
      DO i = 17, 64
         x = w(i - 15)
         y = w(i - 2)
         x = IEOR(IEOR(ISHFTC(x, -7, 32), ISHFTC(x, -18, 32)), SHIFTR(x, 3))
         y = IEOR(IEOR(ISHFTC(y, -17, 32), ISHFTC(y, -19, 32)), SHIFTR(y, 10))
         w(i) = IAND(w(i - 16) + x + w(i - 7) + y, mask32)
      END DO
      a = hash(1)
      b = hash(2)
      c = hash(3)
      d = hash(4)
      e = hash(5)
      f = hash(6)
      g = hash(7)
      h = hash(8)
      DO i = 1, 64
         x = IEOR(IEOR(ISHFTC(e, -6, 32), ISHFTC(e, -11, 32)), ISHFTC(e, -25, 32))
         y = IEOR(IEOR(ISHFTC(a, -2, 32), ISHFTC(a, -13, 32)), ISHFTC(a, -22, 32))
         t1 = h + x + IEOR(IAND(e, f), IAND(NOT(e), g)) + sha256_k(i) + w(i)
         t2 = y + IEOR(IEOR(IAND(a, b), IAND(a, c)), IAND(b, c))
         h = g
         g = f
         f = e
         e = IAND(d + t1, mask32)
         d = c
         c = b
         b = a
         a = IAND(t1 + t2, mask32)
      END DO
      hash = IAND(hash + [a, b, c, d, e, f, g, h], mask32)
   END SUBROUTINE sha256_block
END MODULE qvf_archive
