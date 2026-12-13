FROM python:3.12-slim@sha256:5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
WORKDIR /app
COPY docs/protocols/requirements.txt .
RUN python -m pip install --no-cache-dir --no-deps -r requirements.txt && python -m pip check
COPY docs/protocols/gate_schema.json docs/protocols/
COPY src/roman_verification.py src/roman_block_null.py src/progress.py src/
COPY tests/test_roman_verification.py tests/
ENTRYPOINT ["python", "/app/src/roman_verification.py"]
