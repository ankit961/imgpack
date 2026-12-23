/* imgpack_jni.c -- Android / Java binding for imgpack. Java side: class imgpack.ImgPack */
#include <jni.h>
#include "imgpack.h"

static jbyteArray run(JNIEnv *env, jbyteArray in, jint level, jint threads, jboolean verify, int pack)
{
  if (!in) return NULL;
  const jsize n = (*env)->GetArrayLength(env, in);
  jbyte *p = (*env)->GetByteArrayElements(env, in, NULL);
  if (!p) return NULL;
  uint8_t *out = NULL; size_t on = 0;
  const int rc = pack ? imgpack_compress((const uint8_t *)p, (size_t)n, &out, &on, level, threads, verify)
                      : imgpack_decompress((const uint8_t *)p, (size_t)n, &out, &on, threads);
  (*env)->ReleaseByteArrayElements(env, in, p, JNI_ABORT);
  if (rc != IMGPACK_OK) return NULL;
  jbyteArray res = on <= 0x7FFFFFFF ? (*env)->NewByteArray(env, (jsize)on) : NULL;
  if (res && on) (*env)->SetByteArrayRegion(env, res, 0, (jsize)on, (const jbyte *)out);
  imgpack_free(out);
  return res;
}

JNIEXPORT jbyteArray JNICALL Java_imgpack_ImgPack_compress(JNIEnv *env, jclass cls, jbyteArray in, jint level, jint threads, jboolean verify)
{ (void)cls; return run(env, in, level, threads, verify, 1); }

JNIEXPORT jbyteArray JNICALL Java_imgpack_ImgPack_decompress(JNIEnv *env, jclass cls, jbyteArray in, jint threads)
{ (void)cls; return run(env, in, 0, threads, 0, 0); }
