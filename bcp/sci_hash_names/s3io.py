"""S3 access through a named AWS profile. The default credentials are never used."""

from __future__ import annotations

import csv
import io
from collections import Counter

from . import ENCODING

DEFAULT_PROFILE = "biohub"
# The login command names the sign-in profile, not the profile in use, on
# purpose: ``lattice`` is the SSO sign-in profile, and ``biohub`` only assumes
# a role with ``lattice`` as its source. Logging in to ``lattice`` is what
# renews the token for ``biohub``.
SSO_LOGIN_HINT = "aws sso login --profile lattice"

# botocore exception classes raised when the SSO token is missing or expired,
# and AWS error codes for an expired session. Matched exactly: an AccessDenied
# that merely names an AWSReservedSSO_... role is a permission error.
_TOKEN_ERROR_CLASSES = frozenset(
    {"SSOTokenLoadError", "UnauthorizedSSOTokenError", "TokenRetrievalError"}
)
_EXPIRED_ERROR_CODES = frozenset(
    {"ExpiredToken", "ExpiredTokenException", "RequestExpired"}
)


def is_token_problem(exc: Exception) -> bool:
    """True when ``exc`` means the AWS token is missing or has expired."""
    if type(exc).__name__ in _TOKEN_ERROR_CLASSES:
        return True
    response = getattr(exc, "response", None)
    code = response.get("Error", {}).get("Code") if isinstance(response, dict) else None
    return code in _EXPIRED_ERROR_CODES


def describe_s3_error(exc: Exception, profile: str) -> str:
    """Message for an S3 failure. The original error text is always kept."""
    text = f"{type(exc).__name__}: {exc}"
    if is_token_problem(exc):
        return (
            f"The AWS token for profile {profile!r} has expired or is missing. "
            f"Run:  {SSO_LOGIN_HINT}\n(original error: {text})"
        )
    return f"S3 read failed with profile {profile!r}: {text}"


class S3AccessError(RuntimeError):
    """S3 could not be read; the message says what to do."""


def split_uri(uri: str) -> tuple[str, str]:
    if not uri.startswith("s3://"):
        raise ValueError(f"not an s3:// URI: {uri}")
    bucket, _, key = uri[5:].partition("/")
    return bucket, key


class S3Store:
    """Read-only view of S3 for one AWS profile."""

    def __init__(self, profile: str = DEFAULT_PROFILE):
        if not profile:
            raise ValueError("an AWS profile name is required")
        import boto3

        self.profile = profile
        # profile_name is always given, so boto3 never falls back to the
        # default credential chain.
        try:
            self._client = boto3.Session(profile_name=profile).client("s3")
        except Exception as exc:  # noqa: BLE001 - e.g. the profile does not exist
            raise self._guard(exc) from exc

    def _guard(self, exc: Exception) -> Exception:
        return S3AccessError(describe_s3_error(exc, self.profile))

    def list_uris(self, prefix_uri: str) -> list[str]:
        bucket, prefix = split_uri(prefix_uri)
        uris: list[str] = []
        try:
            paginator = self._client.get_paginator("list_objects_v2")
            for page in paginator.paginate(Bucket=bucket, Prefix=prefix):
                for obj in page.get("Contents", []):
                    uris.append(f"s3://{bucket}/{obj['Key']}")
        except Exception as exc:  # noqa: BLE001 - re-raised with advice
            raise self._guard(exc) from exc
        return uris

    def read_text(self, uri: str) -> str:
        bucket, key = split_uri(uri)
        try:
            body = self._client.get_object(Bucket=bucket, Key=key)["Body"].read()
        except Exception as exc:  # noqa: BLE001
            raise self._guard(exc) from exc
        return body.decode(ENCODING)

    def count_column(self, uri: str, column: str) -> Counter:
        """Count the rows of a CSV object under each value of ``column``."""
        bucket, key = split_uri(uri)
        try:
            body = self._client.get_object(Bucket=bucket, Key=key)["Body"]
            return count_csv_column(
                io.TextIOWrapper(body, encoding=ENCODING, newline=""), column, uri
            )
        except ValueError:
            raise
        except Exception as exc:  # noqa: BLE001
            raise self._guard(exc) from exc


def count_csv_column(handle, column: str, source: str) -> Counter:
    reader = csv.reader(handle)
    header = next(reader, None)
    if header is None or column not in header:
        raise ValueError(f"{source}: no {column} column")
    index = header.index(column)
    counts: Counter = Counter()
    for row in reader:
        if index < len(row) and row[index]:
            counts[row[index]] += 1
    return counts
